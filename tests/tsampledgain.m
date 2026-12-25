classdef tsampledgain < matlab.unittest.TestCase
    % Exact gains for sampled outputs with disturbance-driven diffusion.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function finiteHorizons(tc)
            % For dx = -0.1*x dt + w dW and z_k = 2*x(k), the largest
            % output energy per unit input energy is approached by a pulse
            % just before sample one. Each subsequent sample adds a factor
            % exp(-0.2) times the previous sample's contribution.
            for n = [1 2 5]
                [g,info] = mvst_l2gain_sd_hybrid(-0.1,0,2,1,n,{0},{1},1e-6);
                exact = 2*sqrt(sum(exp(-0.2*(0:n-1))));
                tc.verifyEqual(g,exact,'RelTol',2e-6);
                tc.verifyFalse(info.adaptive);
                tc.verifyEqual(info.Nper,n);
            end
        end

        function adaptiveHorizon(tc)
            [g,info] = mvst_l2gain_sd_hybrid(-0.1,0,2,1,[],{0},{1},1e-6);
            tc.verifyTrue(info.adaptive && info.converged);
            tc.verifyLessThanOrEqual(info.increment,5e-4);
            tc.verifyEqual(g,2/sqrt(1-exp(-0.2)),'RelTol',2e-6);
        end

        function endOfFlow(tc)
            % The kernel exp(2*a*(1-t)) is largest at the initial time,
            % which is the end of the backward flow.
            a = 0.3;
            g = mvst_l2gain_sd_hybrid(a,0,1,1,1,{0},{1},1e-6);
            tc.verifyEqual(g,exp(a),'RelTol',2e-6);
        end

        function interiorCrossing(tc)
            % In backward time the kernel is (1.5*sin(r*pi*t))^2.
            % Two crossings around t = 1/(2*r) can lie in one ODE step.
            for r = [1 0.73 1.13]
                A = r*pi*[0 -1;1 0];
                g = mvst_l2gain_sd_hybrid(A,zeros(2,1),[1.5 0],1,1,{}, ...
                    {[0;1]},1e-6);
                tc.verifyEqual(g,1.5,'RelTol',1e-6);
            end
        end

        function interiorMultipleInputs(tc)
            % Independent noises with a common state direction give the
            % same scalar kernel multiplied by the matrix D'*D.
            A = 0.83*pi*[0 -1;1 0];
            D = [1 2;2 0];
            g = mvst_l2gain_sd_hybrid(A,zeros(2),[1.5 0],1,1,{}, ...
                {[0;1]*D(1,:),[0;1]*D(2,:)},1e-6);
            tc.verifyEqual(g,1.5*norm(D),'RelTol',1e-6);
        end

        function failedBracket(tc)
            % The first sample alone gives gain 2^62. Two failed searches
            % must never be treated as equal successive estimates.
            for n = {1,[]}
                tc.verifyError(@() mvst_l2gain_sd_hybrid(-0.1,0,2,1,n{1}, ...
                    {0},{2^61}),'mvst:l2gain_sd_hybrid:nohi');
            end
        end

        function multipleInputs(tc)
            % Two independent Brownian motions give rate w'*D'*D*w.
            D = [1 2;2 0];
            g = mvst_l2gain_sd_hybrid(-1,[0 0],1,1,1,{}, ...
                {D(1,:),D(2,:)},1e-6);
            tc.verifyEqual(g,norm(D),'RelTol',2e-6);
        end

        function smallDisturbance(tc)
            % A fixed absolute margin on gamma^2 would dominate this gain.
            g = mvst_l2gain_sd_hybrid(-0.1,0,2,1,1,{0},{2e-6},1e-8);
            tc.verifyEqual(g,4e-6,'AbsTol',1e-8);
        end
    end
end
