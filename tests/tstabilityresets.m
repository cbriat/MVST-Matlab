classdef tstabilityresets < matlab.unittest.TestCase
%TSTABILITYRESETS  Independent checks of the scheduled reset and timer tests.
    methods (TestClassSetup)
        function paths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end
    methods (Test)
        function mixedJumps(tc)
            S = mvst.System.impulsive(-1,1,4,'Jf',1,'lamf',1);
            r = S.stability(struct('T',1));
            tc.verifyEqual(r.class,'impulsive');
            tc.verifyFalse(r.stable);
            tc.verifyEqual(r.margin,log(16)-2,'AbsTol',1e-12);
            tc.verifyError(@() S.stability(),'mvst:stability:dwell');
        end

        function mixedSynthesis(tc)
            tc.requireSolver();
            % First plant is unstable because of the scheduled reset.
            % In the second, the Poisson term makes the flow unstable.
            for data = [4 1 1;0.5 2 2].'
                S = mvst.System.impulsive(-1,0,data(1),'Jf',data(2),'lamf',data(3));
                r = S.stabilize(struct('T',1));
                tc.verifyEqual(r.class,'impulsive');
                tc.verifyFalse(r.feas);
            end
            S = mvst.System.impulsive(-1,1,0.5,'Jf',1,'lamf',1);
            r = S.stabilize(struct('T',1));
            tc.verifyTrue(r.feas);
            tc.verifyEqual(r.Kfun(2),r.Kfun(1),'AbsTol',1e-12);
        end

        function allChannels(tc)
            J = reshape([0.5 1],1,1,2);
            S = mvst.System.impulsive(0,1,J);
            r = S.stability(struct('T',1));
            tc.verifyFalse(r.stable);
            tc.verifyEqual(exp(r.margin),1.25,'AbsTol',1e-12);
            md = struct('A0',-1,'Ac',0.5,'J',J,'Jf',2,'lamf',0.25);
            T = [0.1 0.5 1];
            r = mvst_stability(md,struct('T',T));
            % The generator is -2 + 1/4 + (4-1)/4 = -1.
            tc.verifyEqual(r.curve.radius,1.25*exp(-T),'AbsTol',1e-12);
            tc.verifyEqual(r.stable,[false true true]);
        end

        function noncommutingResets(tc)
            A = [-1 1;0 -0.25];
            J = cat(3,[0 1;0.4 0],[1 0;0 0.2]);
            F = expm(0.7*A);
            L = zeros(4);
            for k = 1:2
                H = J(:,:,k)*F;
                L = L+kron(H,H);
            end
            r = mvst_stability(struct('A',A,'J',J),struct('T',0.7));
            tc.verifyEqual(exp(r.margin),max(abs(eig(L))),'AbsTol',1e-10);
        end

        function commonReset(tc)
            S = mvst.System.switched({-1},{0},'J',4);
            r = S.stability(struct('T',1));
            tc.verifyFalse(r.stable);
            tc.verifyEqual(r.margin,log(16)-2,'AbsTol',1e-12);
        end

        function unstableSampled(tc)
            S = mvst.System.sampled(-1,0,4,1,'Q',1,'R',1);
            r = S.stabilize(struct('maxit',4));
            tc.verifyFalse(r.info.converged);
            tc.verifyFalse(r.check.stable);
            tc.verifyEqual(r.check.margin,log(16)-2,'AbsTol',1e-12);
        end

        function sampledValue(tc)
            % x(t) = j*x(0-) + t*u on the unit interval. Integrate the
            % running cost exactly and solve the scalar Bellman equation.
            j = -0.75;
            S = mvst.System.sampled(0,1,j,1,'Q',1,'R',1,'S',0.2);
            r = S.stabilize();
            d = 1+1/3+0.2; b = 0.5+0.2;
            a = d-j^2*(d+1-2*b);
            p = (-a+sqrt(a^2+4*j^2*(d-b^2)))/2;
            K = -j*(b+p)/(d+p);
            tc.verifyTrue(r.info.converged && r.check.stable);
            tc.verifyEqual(r.K,K,'AbsTol',1e-8);
            tc.verifyEqual(r.P,[1+p b+p;b+p d+p],'AbsTol',1e-8);
            tc.verifyEqual(exp(r.check.margin),(j+K)^2,'AbsTol',1e-8);
            out = mvst_igre_periodic_sd(0,1,[],[],1,1,1,struct('J',j,'S',0.2));
            tc.verifyEqual(out.Pfun(1),diag([p 0]),'AbsTol',1e-8);
            tc.verifyEqual(out.Pfun(0),r.P,'AbsTol',1e-8);
        end

        function zeroStateReset(tc)
            S = mvst.System.sampled(0,1,0,1,'Q',1);
            r = S.stabilize();
            tc.verifyEqual(r.K,0);
            tc.verifyEqual(r.check.margin,-Inf);
        end

        function nonpositiveInput(tc)
            tc.verifyError(@() mvst_igre_periodic_sd(-1,0,[],[],0,-1,1), ...
                'mvst:igre_periodic_sd:inputBlock');
        end

        function unstableFrozenMode(tc)
            tc.requireSolver();
            sys = struct('A0',reshape([0.25 0.25],1,1,2),'J',0.5);
            r = mvst_stab_sos_modes(sys,struct('type','switched','Tbar',1,'deg',2));
            tc.verifyFalse(r.feas);
        end

        function frozenDiffusionAndRate(tc)
            tc.requireSolver();
            sys = struct('A0',reshape([-0.5 -0.5],1,1,2),'J',0.25, ...
                'Ac',reshape([0.9 0.9],1,1,1,2));
            opts = struct('type','switched','Tbar',1,'deg',2,'alpha',0.25);
            r = mvst_stab_sos_modes(sys,opts);
            tc.verifyFalse(r.feas);
            opts.alpha = 0.1;
            r = mvst_stab_sos_modes(sys,opts);
            tc.verifyTrue(r.feas);
            tc.verifyEqual(r.Pfun{1}(4),r.Pfun{1}(1),'AbsTol',1e-10);
            tc.verifyGreaterThanOrEqual(0.09*r.Pfun{1}(1),r.slack-1e-6);
        end

        function noncommutingMaximum(tc)
            tc.assumeTrue(exist('linprog','file')==2);
            A = [-1 0 0;8 -1 0;0 1 1];
            J = [0 0.5 0;0 0 0;0 0 0];
            r = mvst_pos_stability(struct('A',A,'J',J,'Tbar',3), ...
                struct('class','impulsive','threshold',true,'Trange',[0.01 3]));
            tc.verifyFalse(r.stable);
            tc.verifyTrue(isnan(r.Tstar) || r.Tstar<1);
            tc.verifyGreaterThan(max(abs(eig(J*expm(A)))),1);
        end

        function positiveCertificate(tc)
            tc.assumeTrue(exist('linprog','file')==2);
            A = [0.5 1;0 0.5]; J = diag([0.2 0.1]);
            r = mvst_pos_stability(struct('A',A,'J',J,'Tbar',1.5));
            tc.assertTrue(r.stable);
            tc.verifyGreaterThan(A.'*r.p,zeros(2,1));
            for t = [0 0.2 1 1.5]
                tc.verifyLessThan(J.'*expm(A.'*t)*r.p,r.p);
            end
            tc.verifyEqual(r.lp.Aub(3:4,:),(expm(1.5*A)*J).'-eye(2),'AbsTol',1e-13);
        end
    end

    methods (Access=private)
        function requireSolver(tc)
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
        end
    end
end
