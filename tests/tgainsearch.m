classdef tgainsearch < matlab.unittest.TestCase
    % Independent gain formulas for the deterministic Hamiltonian test.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function timeUnits(tc)
            % a/(s+a) has unit gain for every positive a.
            for a = [1e-200 1e-16 1e-8 1 1e16 1e200]
                g = mvst_l2gain_ct(-a,a,1,0);
                tc.verifyGreaterThanOrEqual(g,1);
                tc.verifyLessThanOrEqual(g,1+1e-4);
            end
        end

        function stateUnits(tc)
            % G(s) = [1;2]*(1/(s+1)+1/4). The peak occurs at zero.
            peak = 1.25*sqrt(5);
            for b = [1e-200 1 1e200]
                g = mvst_l2gain_ct(-1,b,[1;2]/b,[1;2]/4);
                tc.verifyGreaterThanOrEqual(g,peak);
                tc.verifyLessThanOrEqual(g,peak+1e-4);
            end
        end

        function resonance(tc)
            % Two identical channels give a repeated peak away from zero.
            z = 0.1;
            A = kron(eye(2),[0 1;-1 -2*z]);
            B = kron(eye(2),[0;1]);
            C = kron(eye(2),[1 0]);
            peak = 1/(2*z*sqrt(1-z^2));
            for a = [1e-10 1 1e10]
                g = mvst_l2gain_ct(a*A,a*B,C,0);
                tc.verifyGreaterThanOrEqual(g,peak);
                tc.verifyLessThanOrEqual(g,peak+1e-4);
            end
        end

        function narrowPeak(tc)
            % With x = omega^2 the squared magnitude is
            % (a*x^2 + b*x + c)/(x^2 + e*x + 1).
            z = 0.0001141482125;
            p = 0.369021034364; q = -1.29018759608; d = -0.40877488104;
            a = d^2; b = (2*z*d+q)^2-2*d*(d+p);
            c = (d+p)^2; e = 4*z^2-2;
            x = roots([a*e-b 2*(a-c) b-c*e]);
            x = [0; x(imag(x)==0 & x>=0)];
            response = d+(p+1i*q*sqrt(x))./(1-x+2i*z*sqrt(x));
            peak = max([abs(d);abs(response)]);
            g = mvst_l2gain_ct([0 1;-1 -2*z],[0;1],[p q],d);
            tc.verifyGreaterThanOrEqual(g,peak);
            tc.verifyLessThanOrEqual(g,peak+1e-4);
        end

        function endpoints(tc)
            % Around 2^50, consecutive doubles are farther apart than
            % the absolute bisection tolerance.
            peak = 2^50;
            g = mvst_l2gain_ct(-1,peak,1,0);
            tc.verifyGreaterThanOrEqual(g,peak);
            tc.verifyLessThanOrEqual(g,peak*(1+1e-12));
            tc.verifyEqual(mvst_l2gain_ct(-1,0,1,3),3);
            tc.verifyEqual(mvst_l2gain_ct(-1,1,0,0),0);
        end

        function noUpperBound(tc)
            % The peak exceeds all 60 trial levels starting at one.
            tc.verifyError(@()mvst_l2gain_ct(-1,2^62,1,0),'mvst:l2gain_ct:nohi');
        end

        function unstable(tc)
            for a = [0 1e-12 2]
                tc.verifyError(@()mvst_l2gain_ct(a,1,1,0),'mvst:l2gain_ct:unstable');
            end
        end
    end
end
