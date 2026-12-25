classdef tstabzdtmjls < matlab.unittest.TestCase
%TSTABZDTMJLS  Coupled synthesis and independent second-moment checks.
    methods (TestClassSetup)
        function requireSolver(tc)
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
        end
    end
    methods (Test)
        function transitionProbability(tc)
            % The same uncontrolled modes have coupled radius 4p.
            modes = {mvst_mode(0,0,1,1),mvst_mode(2,0,1,1)};
            for p = [0.1 0.25 0.5]
                s = mvst_system(modes,'P',[1-p p;1-p p]);
                r = mvst_stabilize(s);
                tc.verifyEqual(r.feas,4*p<1);
                if r.feas
                    tc.verifyTrue(r.check.stable);
                    tc.verifyEqual(max(abs(r.check.spectrum)),4*p,'AbsTol',1e-10);
                    tc.verifySize(r.K,[1 2]);
                else
                    tc.verifyEmpty(r.K);
                end
            end
        end
        function prescribedRate(tc)
            s = struct('A0',cat(3,0,2),'B0',0,'P',[0.9 0.1;0.9 0.1]);
            for rho = [0.3 0.4 0.5]
                d = struct('type','discrete','rho',rho);
                r = mvst_stabilize(s,struct('dwell',d));
                tc.verifyEqual(r.feas,rho>0.4);
            end
        end
        function stableModesUnstableChain(tc)
            A = [0 2;0 0];
            s = struct('A0',cat(3,A,A'),'B0',zeros(2,1),'P',[0 1;1 0]);
            r = mvst_stabilize(s);
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.K);
        end
        function diffusionOnly(tc)
            % min_K [(2+K)^2+K^2] = 2. Omitting Bc would give zero.
            md = mvst_mode(2,1,1,1,'Bc',1);
            s = mvst_system({md,md},'P',[0 1;1 0]);
            r = mvst_stabilize(s);
            tc.verifyFalse(r.feas);
        end
        function controlAndNoise(tc)
            md1 = mvst_mode([1.1 0.3;0 1.05],eye(2),eye(2),eye(2), ...
                'Ac',0.15*eye(2));
            md2 = mvst_mode([1.05 -0.4;0.2 1.1],eye(2),eye(2),eye(2), ...
                'Ac',cat(3,0.15*eye(2),0.1*eye(2)), ...
                'Bc',cat(3,0.1*eye(2),zeros(2)));
            P = [0.7 0.3;0.4 0.6];
            s = mvst_system({md1,md2},'P',P);
            obj = mvst.System.fromstruct(s);
            r = obj.stabilize(struct('dwell',struct('type','discrete','rho',0.6)));
            tc.assertTrue(r.feas);
            G = zeros(8);
            for i=1:2
                md = s.modes{i}; K = r.K{i};
                F = md.A+md.B*K;
                H = kron(F,F);
                for l=1:md.Nc
                    F = md.Ac(:,:,l)+md.Bc(:,:,l)*K;
                    H = H+kron(F,F);
                end
                G(:,4*(i-1)+(1:4)) = kron(P(i,:)',H);
            end
            radius = max(abs(eig(G)));
            tc.verifyLessThan(radius,0.6);
            tc.verifyEqual(radius,max(abs(r.check.spectrum)),'AbsTol',1e-9);
        end
        function zeroProbability(tc)
            % The unstable mode is visited at most once.
            m1 = mvst_mode(2,zeros(1,0),1,zeros(0));
            m2 = mvst_mode(0.5,zeros(1,0),1,zeros(0));
            r = mvst_stabilize(mvst_system({m1,m2},'P',[0 1;0 1]));
            tc.assertTrue(r.feas);
            tc.verifySize(r.K{1},[0 1]);
            tc.verifyEqual(max(abs(r.check.spectrum)),0.25,'AbsTol',1e-10);
        end
        function directedCycle(tc)
            % Reversing the edges changes the coupled radius from 4 to 0.
            E = eye(3);
            P = E([2 3 1],:);
            md = cell(1,3);
            for i=1:3
                md{i} = mvst_mode(2*P(i,:)'*E(i,:),zeros(3,1),eye(3),1);
            end
            f = mvst_stabilize(mvst_system(md,'P',P));
            b = mvst_stabilize(mvst_system(md,'P',P'));
            tc.verifyFalse(f.feas);
            tc.assertTrue(b.feas);
            tc.verifyLessThan(max(abs(b.check.spectrum)),1e-7);
        end
        function oneMode(tc)
            s = struct('A0',0.5,'B0',0,'P',1);
            r = mvst.System.fromstruct(s).stabilize();
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.class,'dtmjls');
            tc.verifyEqual(max(abs(r.check.spectrum)),0.25,'AbsTol',1e-10);
        end
        function noiseControlOnly(tc)
            s = struct('A0',cat(3,0.5,0.5),'Ac',2,'Bc',1,'P',[0 1;1 0]);
            r = mvst_stabilize(s);
            tc.assertTrue(r.feas);
            tc.verifyLessThan(prod(cellfun(@(K) 0.25+(2+K)^2,r.K)),1);
            s.A0 = zeros(1,1,3); s.P = eye(3); s.B0 = ones(1,1,2);
            tc.verifyError(@()mvst_stabilize(s),'mvst:stabilize:channels');
        end
        function invalidData(tc)
            md = mvst_mode(0,1,1,1);
            for P = {[],[0 0;1 0],[1 0;1.1 -0.1],[NaN 0;1 0],eye(3)}
                s = mvst_system({md,md},'P',P{1});
                tc.verifyError(@()mvst_stabilize(s,struct('class','dtmjls')), ...
                    'mvst:stabilize:transition');
            end
            s = mvst_system({md,md},'P',eye(2));
            for d = {struct('type','range'),struct('rho',1.1),struct('rho',0)}
                tc.verifyError(@()mvst_stabilize(s,struct('dwell',d{1})), ...
                    'mvst:stabilize:discrete');
            end
        end
    end
end
