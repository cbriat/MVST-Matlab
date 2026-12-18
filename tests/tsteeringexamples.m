classdef tsteeringexamples < matlab.unittest.TestCase
%TSTEERINGEXAMPLES  Check the sampled-data examples of Chapter 7.
%   From matlab/tests, run runtests('tsteeringexamples').
%   The reference costs and input blocks were computed independently
%   by integrating the moment transitions with DOP853.

    methods (TestClassSetup)
        function addPaths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            import matlab.unittest.fixtures.PathFixture
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
            tc.applyFixture(PathFixture(fullfile(root,'examples')));
        end
    end
    methods (Test)
        function constantDrift(tc)
            data = ex_steer_data();
            tc.checkSolution(data.sd,8.9689173666,0.2184569172, ...
                [-1.03447456 0.40296107; 0.40296107 -1.07622898]);
        end
        function varyingDrift(tc)
            data = ex_steer_data();
            s = data.sd;
            s.A = @(t) data.sd.A + [0 0;1.5 0]*exp(-t);
            tc.checkSolution(s,19.1897201872,0.2302790373, ...
                [-0.19166711 -0.10362488; -0.10362488 -0.81460709]);
        end
    end
    methods (Access=private)
        function checkSolution(tc,s,cost,minimum,M)
            X0 = diag([3 0.5]);
            Xf = diag([1 1.6]);
            r = ex_steer_sd_solve(s,X0,Xf,3);
            tc.verifySize(r.pivots,[1 9]);
            tc.verifyGreaterThan(r.pivots,0);
            tc.verifyEqual(min(r.pivots),minimum,'AbsTol',1e-8);
            tc.verifyEqual(r.M,M,'AbsTol',1e-7);
            tc.verifyEqual(r.cost,cost,'AbsTol',1e-7);
            tc.verifyLessThan(norm(r.Sigma(:,:,end)-Xf,'fro'),1e-7);
            tc.verifyEqual(r.t(end),3);
        end
    end
end
