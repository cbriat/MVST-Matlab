classdef tocdiscrete < matlab.unittest.TestCase
    methods (TestClassSetup)
        function paths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end

    methods (Test)
        function noStabilizingControl(tc)
            requireSolver(tc);
            d = struct('type','discrete');
            md = mvst_mode(2,0,1,1);
            a = mvst_oc_sos(md,[],d);
            b = mvst_oc_sos_modes(mvst_system(md),[],d);
            for item={a,b}
                r=item{1};
                tc.verifyFalse(r.feas);
                tc.verifyEmpty(r.P); tc.verifyEmpty(r.K);
                tc.verifyTrue(isnan(r.cost.primal) && isnan(r.cost.dual));
            end
        end

        function scalar(tc)
            requireSolver(tc);
            % P = 1 + P/(4*(1+P)), K = -P/(2*(1+P)).
            r = mvst_oc_sos(mvst_mode(0.5,1,1,1),[],struct('type','discrete'));
            p = (1+sqrt(65))/8;
            k = -p/(2*(1+p));
            tc.assertTrue(r.feas);
            tc.verifyEqual([r.P r.K r.Theta],[p k 1+p],'AbsTol',1e-6);
            tc.verifyEqual([r.cost.primal r.cost.dual],[p p],'AbsTol',1e-6);
            tc.verifyEqual((1+r.K^2)/(1-(0.5+r.K)^2),p,'AbsTol',1e-6);
        end

        function noisy(tc)
            requireSolver(tc);
            % With P=2, x+ = x/2+u+(x/4-u/2)*noise has Theta=7/2.
            % The cross coefficient is 3/4, so set Q=2-5/8+9/56.
            md = mvst_mode(0.5,1,2-5/8+9/56,1,'Ac',0.25,'Bc',-0.5,'X0',3);
            d = struct('type','discrete');
            r = mvst_oc_sos(md,[],d);
            tc.assertTrue(r.feas);
            tc.verifyEqual([r.P r.K r.Theta],[2 -3/14 3.5],'AbsTol',1e-6);
            tc.verifyEqual([r.cost.primal r.cost.dual],[6 6],'AbsTol',1e-6);
            % The absent transition matrix defaults to the identity.
            z = mvst_oc_sos_modes(mvst_system(md),[],d);
            tc.assertTrue(z.feas);
            tc.verifyEqual([z.P{1} z.K{1} z.cost.dual],[2 -3/14 6],'AbsTol',1e-6);
        end

        function markov(tc)
            requireSolver(tc);
            % Prescribe P=[2;4] and use completion of squares to choose Q.
            T = [0.25 0.75; 0.5 0.5];
            p = [2;4]; h = T*p;
            a = [0.5;-0.2]; b = [1;0.5]; c = [0.25;0.25]; d = [0.5;-0.25];
            r = [1;2]; s = [0.2;-0.05];
            theta = r + h.*(b.^2+d.^2);
            k = -(s+h.*(a.*b+c.*d))./theta;
            q = p - h.*(a.^2+c.^2) + theta.*k.^2;
            x0 = [2;3]; modes = cell(1,2);
            for i = 1:2
                modes{i} = mvst_mode(a(i),b(i),q(i),r(i),'S',s(i), ...
                    'Ac',c(i),'Bc',d(i),'X0',x0(i));
            end
            sys = mvst_system(modes,'P',T,'pi0',[0.75 0.25]);
            z = mvst_oc_sos_modes(sys,[],struct('type','discrete'));
            tc.assertTrue(z.feas);
            tc.verifyEqual([z.P{:}],p.','AbsTol',1e-6);
            tc.verifyEqual([z.K{:}],k.','AbsTol',1e-6);
            tc.verifyTrue(isnan(z.cost.riccati));
            tc.verifyEqual([z.cost.primal z.cost.dual],[6 6],'AbsTol',1e-6);
            % Independent forward evaluation, from the mode at each step.
            mass = x0.*sys.pi0(:);
            v = 0;
            for step = 1:100
                v = v + mass.'*(q + 2*s.*k + r.*k.^2);
                mass = T.'*(mass.*((a+b.*k).^2 + (c+d.*k).^2));
            end
            tc.verifyEqual(v,6,'AbsTol',1e-10);
        end

        function inputNoise(tc)
            requireSolver(tc);
            % 1-2p-p^2/(1+4p)=0 for control diffusion of intensity 2.
            s=struct('A0',-1,'B0',1,'Q',1,'R',1,'Bc',2);
            a=mvst_oc_sos(s); s.Ac=0; b=mvst_oc_sos(s);
            tc.assertTrue(a.feas && b.feas);
            p=(1+sqrt(10))/9;
            tc.verifyEqual([a.P a.cost.dual b.P],[p p p],'AbsTol',1e-6);
            s.Ac=ones(1,1,2);
            tc.verifyError(@() mvst_oc_sos(s),'mvst:oc_sos:noise');
            s.Ac=0; s.J=2;
            tc.verifyError(@() mvst_oc_sos(s),'mvst:oc_sos:jumps');
            s=rmfield(s,'J'); s.Jf=1; s.lamf=-1;
            tc.verifyError(@() mvst_oc_sos(s),'mvst:oc_sos:poisson');
            s.lamf=1; s.BJf=ones(1,1,2);
            tc.verifyError(@() mvst_oc_sos(s),'mvst:oc_sos:poisson');
        end

        function continuousOverride(tc)
            requireSolver(tc);
            sys = mvst_system(mvst_mode(-1,1,1,2,'S',0.1));
            cost = {struct('Q',3,'R',1,'S',0)};
            z = mvst_oc_sos_modes(sys,cost,[],struct('riccati',true));
            tc.assertTrue(z.feas);
            tc.verifyEqual(z.cost.riccati,z.Pric{1},'AbsTol',1e-12);
            tc.verifyEqual([z.P{1} z.K{1} z.Pric{1} z.Kric{1}],[1 -1 1 -1], ...
                'AbsTol',1e-6);
        end

        function couplingData(tc)
            md = mvst_mode(0.5,1,1,1);
            d = struct('type','discrete');
            sys = mvst_system({md,md},'Pi',[-1 1;2 -2]);
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:generator');
            sys.P = eye(2);
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:generator');
            sys.Pi = zeros(2);
            for transition = {1, [1 0;0 2], [1 0;-1 2], [NaN 0;0 1]}
                sys.P = transition{1};
                tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:transition');
            end
            sys.P = eye(2); sys.pi0 = [1 1];
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:pi0');
            sys.pi0 = [1 0];
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d,struct('riccati',true)), ...
                'mvst:oc_sos_modes:riccati');
        end

        function separateResets(tc)
            md = mvst_mode(-1,1,1,1,'Jf',2,'lamf',0.1);
            d = struct('type','discrete');
            tc.verifyError(@() mvst_oc_sos(md,[],d),'mvst:oc_sos:jumps');
            sys = mvst_system(md);
            tc.verifyError(@() mvst_oc_sos_modes(sys),'mvst:oc_sos_modes:jumps');
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:jumps');
            sys = mvst_system(mvst_mode(0.5,1,1,1),'J',0.5);
            tc.verifyError(@() mvst_oc_sos_modes(sys,[],d),'mvst:oc_sos_modes:jumps');
        end
    end
end

function requireSolver(tc)
tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
    'Run mvst_setup with SOSTOOLS and SeDuMi for this test.');
end
