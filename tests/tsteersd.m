classdef tsteersd < matlab.unittest.TestCase
%TSTEERSD  Direct tests of the sampled-data steering solver.
    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end

    methods (Test)
        function constantDrift(tc)
            s = tc.plant();
            % Independent reference from the interval moment transitions.
            tc.verifySteering(s,[-1.03447456 0.40296107;0.40296107 -1.07622898], ...
                0.2184569172,-eye(2));
        end

        function varyingDrift(tc)
            s = tc.plant();
            s.A = @(t) [0 1;1.5*exp(-t) 0];
            % This old stationary point reaches the target with a negative
            % input block at t = 2.1. It must never be accepted as a root.
            old = [-0.17039778646 -0.53191906477;-0.53191906477 -1.35822253767];
            tc.verifySteering(s,[-0.19166711 -0.10362488;-0.10362488 -0.81460709], ...
                0.2302790373,old);
        end

        function objectDispatch(tc)
            % u=0 on [0,1), u=K*x(1) on [1,2). With a target 1/4,
            % K=-1/2 minimizes the cost. K=-3/2 also reaches the target.
            S = mvst.System.sampled(0,1,1,1);
            r = S.steer(0.25,2,struct('X0',1));
            tc.verifyEqual(r.class,'sd');
            tc.verifyNumElements(r.K,1);
            tc.verifyEqual(r.K{1},-0.5,'AbsTol',1e-7);
            tc.verifyEqual(r.pivots,2,'AbsTol',1e-6);
        end

        function multipleInputs(tc)
            % A positive diagonal does not imply a positive definite block.
            s = struct('A',zeros(2),'B',eye(2),'Tbar',1,'Q',zeros(2),'R',eye(2));
            opts = struct('X0',eye(2),'M0',[0 2;2 0]);
            tc.verifyWarning(@() mvst_steer(s,eye(2),2,opts),'mvst:steer:restart');
            r = mvst_steer(s,diag([0.25 4]),2,struct('X0',eye(2)));
            tc.verifyEqual(r.K{1},diag([-0.5 1]),'AbsTol',1e-6);
            tc.verifyEqual(r.pivots,0.5,'AbsTol',1e-6);
        end

        function noPositiveBlock(tc)
            s = struct('A',0,'B',0,'Tbar',1,'Q',0,'R',0);
            for weight = [0 -1]
                s.R = weight;
                tc.verifyError(@() mvst_steer(s,1,2,struct('X0',1)), ...
                    'mvst:steer_newton:initialGap');
            end
        end

        function incompleteIntegration(tc)
            % The covariance exceeds the integration limit before T.
            s = struct('A',11,'B',1,'Tbar',1,'Q',0,'R',1);
            tc.verifyError(@() mvst_steer(s,1,1,struct('X0',1)), ...
                'mvst:steer_newton:initialGap');
        end

        function nonzeroCrossWeight(tc)
            % One active interval of length one with x'=u and S=1/2.
            % The augmented input coefficient is R+S+M and K=-(M+S)/(R+S+M).
            s = struct('A',0,'B',1,'Tbar',1,'Q',0,'R',1,'S',0.5);
            r = mvst_steer(s,0.25,2,struct('X0',1));
            tc.verifyEqual(r.M,0.5,'AbsTol',1e-6);
            tc.verifyEqual(r.K{1},-0.5,'AbsTol',1e-6);
        end

        function noInteriorSample(tc)
            s = struct('A',0,'B',1,'Tbar',1,'Q',0,'R',1);
            r = mvst_steer(s,1,1,struct('X0',1));
            tc.verifyEmpty(r.K);
            tc.verifyEmpty(r.pivots);
            tc.verifyError(@() mvst_steer(s,0.25,1,struct('X0',1)), ...
                'mvst:steer:noConvergence');
        end

        function partialLastInterval(tc)
            s = struct('A',0,'B',1,'Tbar',1,'Q',0,'R',1,'J',2);
            r = mvst_steer(s,1,1.5,struct('X0',1));
            tc.verifyEqual(r.K{1},-2,'AbsTol',1e-6);
            tc.verifyEqual(r.pivots,1,'AbsTol',1e-6);
            tc.verifyEqual(r.Sigma(:,:,end),1,'AbsTol',1e-7);
        end

        function multipleNoiseChannels(tc)
            s = struct('A',0,'B',1,'Tbar',1,'Q',0,'R',1, ...
                'Ac',reshape([0.2 0.1],1,1,2));
            target = exp(0.1);
            r = mvst_steer(s,target,2,struct('X0',1));
            tc.verifyEqual(r.Sigma(:,:,end),target,'AbsTol',1e-7);
            tc.verifyEqual(r.K{1},0,'AbsTol',1e-7);
        end

        function exhaustedIterations(tc)
            s = struct('A',0,'B',1,'Tbar',1,'Q',0,'R',1);
            tc.verifyError(@() mvst_steer(s,0.25,2,struct('X0',1,'maxit',1)), ...
                'mvst:steer:noConvergence');
        end

        function oneSidedDifference(tc)
            % At the initial point only negative probes are admissible.
            M = mvst_steer_newton(@restrictedGap,0,1);
            tc.verifyEqual(M,-1,'AbsTol',1e-8);
            function v = restrictedGap(x)
                v = x+1;
                if x>0; v = Inf; end
            end
        end
    end

    methods (Access=private)
        function verifySteering(tc,s,M,minimum,seed)
            Xf = diag([1 1.6]);
            o = struct('X0',diag([3 0.5]));
            r = mvst_steer(s,Xf,3,o);
            tc.verifyEqual(r.M,M,'AbsTol',1e-7);
            tc.verifyEqual(r.t(end),3);
            tc.verifySize(r.pivots,[1 9]);
            tc.verifyGreaterThan(r.pivots,0);
            tc.verifyEqual(min(r.pivots),minimum,'AbsTol',1e-8);
            tc.verifyLessThan(norm(r.Sigma(:,:,end)-Xf,'fro'),1e-7);
            tc.verifyEqual(r.res,norm(mvst_vech(r.Sigma(:,:,end)-Xf)));
            o.M0 = seed;
            tc.verifyWarning(@() mvst_steer(s,Xf,3,o),'mvst:steer:restart');
        end
    end

    methods (Static, Access=private)
        function s = plant()
            s = struct('A',[0 1;0 0], 'B',[0;1], 'Tbar',0.3, ...
                'Ac',[0 0;0.1 0], 'Bc',[0;0.1], 'Q',eye(2), 'R',1);
        end
    end
end
