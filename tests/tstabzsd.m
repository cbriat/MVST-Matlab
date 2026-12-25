classdef tstabzsd < matlab.unittest.TestCase
%TSTABZSD  Check the sampled-data design at the reported precision.
    methods (Test)
        function fixedPeriods(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            tc.assumeTrue(exist('place','file')>0 && license('test','Control_Toolbox'), ...
                'This example uses place from Control System Toolbox.');
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
            s = ex_stabz_sd_sos(false);
            tc.verifyEqual([s.omega s.K s.target s.T], ...
                [0.650 -0.845 -2.050 0.800 0.979],'AbsTol',1e-12);
            tc.verifyGreaterThan(s.periodSlack,1e-6);
            tc.verifyTrue(all(isfinite([s.targetSlack s.periodSlack])));
            tc.verifyGreaterThan(s.targetSlack(1:2),1e-6);
            tc.verifyLessThan(s.targetSlack(3:end),0);
            tc.verifyEqual(s.periods,round(s.periods,3));
            tc.verifyEqual(s.gains,round(s.gains,3));
            tc.verifySize(s.gains,[9 2]);
            for i = 1:9
                K = s.gains(i,:);
                tc.verifyLessThan(tc.radius(K,s.periods(i)),1);
                tc.verifyEqual(s.targetSlack(i)>1e-6,tc.radius(K,s.target)<1);
            end
            tc.verifyLessThan(tc.radius(s.K,s.target),0.634);
            tc.verifyLessThan(tc.radius(s.K,s.T),0.999);
            tc.verifyGreaterThan(tc.radius(s.K,0.980),1.001);
        end
    end
    methods (Access=private)
        function r = radius(~,K,T)
            % Integrate the scalar velocity with the input held constant.
            u = 10*expm1(T/10);
            M = [1 u; 0 exp(T/10)] + [10*(u-T); u]*K;
            r = max(abs(eig(M)));
        end
    end
end
