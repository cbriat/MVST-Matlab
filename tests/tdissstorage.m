classdef tdissstorage < matlab.unittest.TestCase
    % Check the returned storage independently of the reported SOS slack.
    methods (TestClassSetup)
        function setup(tc)
            addpath(fullfile(fileparts(mfilename('fullpath')),'..','lib'));
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
        end
    end
    methods (Test)
        function oneModeSystem(tc)
            % At x=w=1 the drift vanishes and the supply is gamma^2-1.
            % The control matrix B is independent of the disturbance Bw.
            md = mvst_mode(-1,7,1,1);
            top = mvst_system(md);
            top.Bw = 1; top.C = 1; top.Dw = 0;
            md.Bw = 1; md.C = 1; md.Dw = 0;
            mixed = mvst_system(md); mixed.C = 1; mixed.Dw = [];
            for model = {md,mvst_system(md),top,mixed}
                for g = [0.5 1.5]
                    sup = struct('type','l2gain','gamma',g);
                    r = mvst_diss_sos(model{1},sup,struct('type','arbitrary'),'feas');
                    tc.verifyEqual(logical(r.feas),g>1);
                end
            end
        end
        function systemChannels(tc)
            sup = struct('type','l2gain','gamma',0.5);
            ct = struct('type','arbitrary');
            md = mvst_mode(-1,0,1,1);
            md.C = 1;
            % Either disturbance alone gives squared gain 1/2.
            flow = mvst_system(md); flow.Dwc = 1;
            md.Jf = 0; md.lamf = 2;
            poi = mvst_system(md); poi.Bdf = 1;
            for model = {flow,poi}
                for g = [0.5 0.65 0.8]
                    sup.gamma = g;
                    r = mvst_diss_sos(model{1},sup,ct,'feas');
                    tc.verifyEqual(logical(r.feas),g^2>0.5);
                end
            end
            md = mvst_mode(-1,0,1,1); md.CJ = 0; md.Bd = 0;
            sampled = mvst_system(md,'J',0); sampled.DJ = 1;
            for g = [0.5 1.5]
                sup.gamma = g;
                r = mvst_diss_sos(sampled,sup,struct('type','periodic','Tbar',1),'feas');
                tc.verifyEqual(logical(r.feas),g>1);
            end
        end
        function conflictingData(tc)
            run = @(s) mvst_diss_sos(s,struct('type','l2gain','gamma',1), ...
                struct('type','arbitrary'),'feas');
            md = mvst_mode(-1,0,1,1);
            for name = {'Bw','C','Dw','Ac','Dwc','Jf','Bdf','lamf','J','Bd','CJ','DJ'}
                copy = md; copy.(name{1}) = 1;
                model = mvst_system(copy); model.(name{1}) = 0;
                tc.verifyError(@() run(model),'mvst:diss_sos:conflict');
            end
            tc.verifyError(@() run(mvst_system({md,md})),'mvst:diss_sos:modeCount');
            tc.verifyError(@() run(struct('A0',cat(3,-1,1))),'mvst:diss_sos:modeCount');
        end
        function diffusionOnly(tc)
            % For dx = -x dt + w dW and z = x, integrating the variance
            % equation gives twice the output energy equal to input energy.
            sys = struct('A0',-1,'C',1,'Dwc',1);
            level = struct('type','l2gain','gamma',0.5);
            ct = struct('type','arbitrary');
            for i = 1:3
                r = mvst_diss_sos(sys,level,ct,'feas');
                tc.verifyFalse(r.feas);
                r = mvst_diss_sos(sys,level,ct,'gamma');
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.gamma,1/sqrt(2),'AbsTol',1e-4);
                tc.verifyGreaterThanOrEqual(r.Sfun(0),0.5);
                tc.verifyLessThanOrEqual(r.Sfun(0),r.gamma^2);
                if i==1; sys.Bw=0; sys.Dw=0; else; sys.Ac=0; end
            end
        end
        function disturbanceWidth(tc)
            % The variance forcing is [1 2]*X3*[1 2]'. The squared
            % induced gain is 5/2, even with no drift input.
            sys = struct('A',-1,'C',1,'Dwc',[1 2]);
            r = mvst_diss_sos(sys,struct('type','l2gain'), ...
                struct('type','arbitrary'),'gamma');
            tc.verifyEqual(r.gamma,sqrt(5/2),'AbsTol',1e-4);
            sys.A = 0;
            r = mvst_diss_sos(sys,struct('type','l2gain','gamma',2), ...
                struct('type','discrete'),'feas');
            tc.verifyFalse(r.feas);
        end
        function trailingChannels(tc)
            for pair = {{0.5,[0.25 2]},{[0.5 0.25],2}}
                a = pair{1}{1}; b = pair{1}{2};
                sys = struct('A0',-1,'C',1,'Ac',reshape(a,1,1,[]), ...
                             'Dwc',reshape(b,1,1,[]));
                r = mvst_diss_sos(sys,struct('type','l2gain','gamma',5), ...
                    struct('type','arbitrary'),'feas');
                tc.assertTrue(r.feas);
                S = r.Sfun(0);
                H = S*[-2+sum(a.^2) a(1)*b(1);a(1)*b(1) sum(b.^2)]+diag([1 -25]);
                tc.verifyLessThan(max(eig(H)),0);
                sys.Ac(1,1,2) = a(end)*(numel(a)==2);
                sys.Dwc(1,1,2) = b(end)*(numel(b)==2);
                ref = mvst_diss_sos(sys,struct('type','l2gain','gamma',5), ...
                    struct('type','arbitrary'),'feas');
                tc.verifyEqual(r.slack,ref.slack,'AbsTol',1e-7);
            end
        end
        function resetInputs(tc)
            % The first reset has zero rate. The second injects [1 2]*w.
            sys = struct('A0',-1,'C',1,'Jf',ones(1,1,2),'lamf',[0;1], ...
                'Bdf',cat(3,[8 8],[1 2]));
            ct = struct('type','arbitrary');
            s = struct('type','l2gain','gamma',1);
            tc.verifyFalse(mvst_diss_sos(sys,s,ct,'feas').feas);
            s.gamma = 5;
            tc.verifyTrue(mvst_diss_sos(sys,s,ct,'feas').feas);
            % The jump input here has one column and the flow input two.
            sys = struct('A0',-1,'Bw',[1 0],'C',1,'J',0,'Bd',0,'DJ',6);
            tc.verifyFalse(mvst_diss_sos(sys,s,ct,'feas').feas);
            sys.DJ = 1;
            tc.verifyTrue(mvst_diss_sos(sys,s,ct,'feas').feas);
        end
        function malformedChannels(tc)
            base = struct('A0',-1,'Bw',1,'C',1,'Jf',1,'CJ',1,'Bd',1);
            solve = @(sys) mvst_diss_sos(sys,struct('type','l2gain'), ...
                struct('type','arbitrary'),'feas');
            for name = {'Dwc','Ac','Bdf','Jf','Dw','DJ','J'}
                sys = base; sys.(name{1}) = [1 1];
                tc.verifyError(@() solve(sys),'mvst:diss_sos:data');
            end
            sys = base; sys.Bdf = ones(1,1,2);
            tc.verifyError(@() solve(sys),'mvst:diss_sos:data');
            sys = base; sys.Dwc = ones(1,1,1,2);
            tc.verifyError(@() solve(sys),'mvst:diss_sos:data');
            for rate = {NaN,-1,[0 1]}
                sys = base; sys.lamf = rate{1};
                tc.verifyError(@() solve(sys),'mvst:diss_sos:rates');
            end
        end
        function constantModes(tc)
            B = [1;0]; C = [1 0]; D = 0.5;
            modes = {[0 1;-2 -1],[0 1;-1 -2]};
            % Stationary moments with unit disturbance power.
            xy = [1.521198 2.261647;4.02701407 1.00583216];
            for i = 1:2
                A = modes{i};
                sys = struct('A0',A,'Bw',B,'C',C,'Dw',D,'Ac',zeros(2),'Dwc',B/10);
                x = xy(i,1); y = xy(i,2); r = -A(2,2)*y/A(2,1);
                c = -r-0.005; h = -A(2,1)*x-A(2,2)*r-y;
                X = [x r c;r y h;c h 1];
                tc.assertGreaterThan(min(eig(X)),0);
                H = [A B]*X(:,1:2);
                tc.verifyLessThan(norm(H+H'+B*B'/100),1e-12);
                result = mvst_diss_sos(sys,struct('type','l2gain'), ...
                    struct('type','arbitrary'),'gamma');
                tc.assertTrue(result.feas);
                tc.verifyGreaterThanOrEqual(result.gamma^2,[C D]*X*[C D]');
                tc.verifyLessThan(result.gamma,sqrt(x+c+0.25)+0.001);
                S = result.Sfun(0);
                tc.verifyGreaterThanOrEqual(min(eig(S)),0);
                L = [A'*S+S*A S*B; B'*S B'*S*B/100-result.gamma^2]+[C D]'*[C D];
                tc.verifyLessThan(max(eig((L+L')/2)),0);
            end
        end
        function sampledOutput(tc)
            B = [1;0]; C = B'; T = 0.3;
            sys = struct('A0',[0 1;-1 -1],'Bw',B,'Ac',zeros(2),'Dwc',B/10, ...
                         'J',eye(2),'CJ',C);
            result = mvst_diss_sos(sys,struct('type','l2gain'), ...
                struct('type','periodic','Tbar',T,'deg',4),'gamma');
            tc.assertTrue(result.feas);
            tc.verifyGreaterThan(result.gamma,2.6980132);
            tc.verifyLessThan(result.gamma,2.7);
            G = result.Sfun(T)-result.Sfun(0)-C'*C;
            tc.verifyGreaterThan(min(eig((G+G')/2)),0);
        end
        function discrete(tc)
            sys = struct('A0',0.5,'Bw',1,'C',1,'Dw',0);
            r = mvst_diss_sos(sys,struct('type','l2gain','gamma',2.2), ...
                struct('type','discrete','deg',2),'feas');
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.info.deg,0);
            L = [0.5;1]*r.Sfun(0)*[0.5 1]+diag([1-r.Sfun(0),-2.2^2]);
            tc.verifyLessThan(max(eig(L)),0);
        end
        function scheduledJumps(tc)
            sys = struct('A0',-1,'Bw',1,'C',1,'Dw',0,'J',0.5);
            for kind = {'arbitrary','minimum','range'}
                dwell = struct('type',kind{1},'Tbar',1,'Tmin',0.4,'Tmax',1);
                r = mvst_diss_sos(sys,struct('type','l2gain','gamma',2),dwell,'feas');
                tc.assertTrue(r.feas);
                tc.verifyGreaterThan(r.Sfun(1)-0.25*r.Sfun(0),0);
            end
        end
    end
end
