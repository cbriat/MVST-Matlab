classdef tsteerflow < matlab.unittest.TestCase
%TSTEERFLOW  Analytical covariance and gain checks for flow equations.
    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end
    methods (Test)
        function integrator(tc)
            S = mvst.System.ct(0,1,'X0',1);
            r = S.steer(0.25,1);
            tc.verifyEqual(r.M,1,'AbsTol',5e-7);
            tc.verifyEqual(r.K(:),-1./(2-r.t(:)),'AbsTol',5e-7);
            tc.verifyEqual(r.Sigma(:),(1-r.t(:)/2).^2,'AbsTol',2e-7);
            tc.verifyEqual(r.res,abs(r.Sigma(end)-0.25),'AbsTol',1e-14);
        end

        function iterationLimit(tc)
            S = mvst.System.ct(0,1,'X0',1);
            tc.verifyError(@() S.steer(0.25,1,struct('maxit',1)), ...
                'mvst:steer:noConvergence');
        end

        function indefiniteCost(tc)
            S = mvst.System.ct(0,1,'R',-1);
            tc.verifyError(@() S.steer(1,1),'mvst:steer_newton:initialGap');
        end

        function incompleteFlow(tc)
            S = mvst.System.ct(1,0,'X0',1);
            tc.verifyError(@() S.steer(1,20),'mvst:steer_newton:initialGap');
        end

        function poisson(tc)
            S = mvst.System.poisson(0,1,reshape([2 0],1,1,2),[0.3 0.1]);
            r = S.steer(exp(0.8),1,struct('X0',1));
            tc.verifyEqual(r.class,'poisson');
            tc.verifyEqual(r.M,0);
            tc.verifyEqual(r.Sigma(:),exp(0.8*r.t(:)),'AbsTol',1e-8);
        end

        function switched(tc)
            S = mvst.System.switched({0,0.5},{1,1},'J',2,'Td',0.5);
            r = S.steer(4*exp(0.5),1,struct('X0',1));
            t = r.t(:);
            ref = ones(size(t));
            ref(t>=0.5) = 4*exp(t(t>=0.5)-0.5);
            tc.verifyEqual(r.class,'switched');
            tc.verifyEqual(r.M,0);
            tc.verifyEqual(r.Sigma(:),ref,'AbsTol',1e-8);
        end

        function switchedAdjoint(tc)
            % The least energy for 2*x(0.5) + integral(u,0.5,1) = 1
            % has u = -0.8 before the switch and u = -0.4 afterwards.
            S = mvst.System.switched({0,0},{1,1},'J',2,'Td',0.5);
            r = S.steer(1,1,struct('X0',1));
            tc.verifyEqual(r.M,0.4,'AbsTol',1e-7);
            tc.verifyEqual(r.K(1),-0.8,'AbsTol',1e-7);
            tc.verifyEqual(r.K(end),-0.4,'AbsTol',1e-7);
        end

        function missingInterval(tc)
            S = mvst.System.switched({0,0},{1,1});
            tc.verifyError(@() S.steer(1,1,struct('X0',1)),'mvst:steer:schedule');
        end

        function markov(tc)
            Pi = [-1 1;2 -2];
            S = mvst.System.mjls({0.25,-0.5},{1,1},Pi,'pi0',[1 0]);
            H = Pi.'+diag([0.5,-1]);
            sigma = @(t) sum(expm(t*H)*[1;0]);
            r = S.steer(sigma(1),1);
            tc.verifyEqual(r.M,0);
            tc.verifyNumElements(r.K,2);
            tc.verifyEqual(r.Sigma(:),arrayfun(sigma,r.t(:)),'AbsTol',1e-8);
        end

        function forcing(tc)
            S = mvst.System.ct(0,1,'W',1);
            tc.verifyError(@() S.steer(1,1),'mvst:steer:forcing');
        end
    end
end
