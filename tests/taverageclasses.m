classdef taverageclasses < matlab.unittest.TestCase
    %TAVERAGECLASSES  Limiting mode probabilities for average cost.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Static)
        function modes = plant(w)
            % Each mode has Riccati solution P_i = 1 since Pi*ones(M,1) = 0.
            modes = arrayfun(@(v) mvst_mode(-0.5,0,1,1,'W',v),w,'UniformOutput',false);
        end
    end
    methods (Test)
        function absorbing(tc)
            modes = tc.plant([1 3]);
            for p = {[1 0],[0 1],[0.25 0.75]}
                sys = mvst_system(modes,'pi0',p{1});
                S = mvst.System.fromstruct(sys);
                r = S.ocaverage();
                tc.verifyEqual(r.piss,p{1});
                tc.verifyEqual(r.rho,p{1}*[1;3],'AbsTol',1e-7);
            end
        end
        function transientCycle(tc)
            % The probabilities h_i of reaching {3,4} from 1 and 2 obey
            % 2*h_1 = 1+h_2 and 3*h_2 = h_1. The class weights are 3/5
            % and 2/5 from mode 1. Within {3,4} the weights are 3/4, 1/4.
            Pi = [-2 1 1 0 0; 1 -3 0 0 2; 0 0 -1 1 0; ...
                   0 0 3 -3 0; 0 0 0 0 0];
            W = [10 20 1 2 7];
            sys = mvst_system(tc.plant(W),'Pi',Pi);
            r = mvst_solve_average(sys);
            tc.verifyEqual(r.piss,[0 0 9/20 3/20 2/5],'AbsTol',1e-14);
            tc.verifyEqual(r.rho,3.55,'AbsTol',2e-7);
            tc.verifyEqual(r.piss,sys.pi0*expm(100*Pi),'AbsTol',1e-12);
        end
        function smallExitRates(tc)
            % The cycle 1 <-> 2 has two small exit rates, a and 3*a.
            % The probability of absorption in mode 3 from mode 1 is
            % h_1 = (a+h_2)/(1+a), where h_2 = h_1/(1+3*a).
            a = 2^(-45);
            Pi = [-(1+a) 1 a 0;1 -(1+3*a) 0 3*a;zeros(2,4)];
            sys = mvst_system(tc.plant(1:4),'Pi',Pi);
            r = mvst_solve_average(sys);
            h = (1+3*a)/(4+3*a);
            tc.verifyEqual(r.piss,[0 0 h 1-h],'AbsTol',1e-14);
        end
        function mixedInitialLaw(tc)
            % State 2 jumps to state 1 at rate 1 and state 3 at rate 3.
            Pi = [0 0 0;1 -4 3;0 0 0];
            sys = mvst_system(tc.plant([1 10 3]),'Pi',Pi,'pi0',[0.5;0.4;0.1]);
            r = mvst_solve_average(sys);
            tc.verifyEqual(r.piss,[0.6 0 0.4],'AbsTol',1e-14);
            tc.verifyEqual(r.rho,1.8,'AbsTol',1e-7);
        end
        function slowIrreducibleChain(tc)
            Pi = 1e-20*[-1 1;2 -2];
            S = mvst.System.mjls({-0.5,-0.5},{0,0},Pi, ...
                                'Q',1,'R',1,'W',1,'pi0',[0 1]);
            r = S.ocaverage();
            tc.verifyEqual(r.piss,[2/3 1/3],'AbsTol',1e-14);
            tc.verifyEqual(r.rho,1,'AbsTol',1e-7);
        end
        function invalidInitialLaw(tc)
            sys = mvst_system(tc.plant([1 3]));
            for p = {[1 -1],[0.3 0.2],[-1 2],[NaN 1]}
                sys.pi0 = p{1};
                tc.verifyError(@() mvst_solve_average(sys),'mvst:solve_average:pi0');
            end
        end
        function invalidGenerator(tc)
            sys = mvst_system(tc.plant([1 3]));
            for G = {[-1 1;1 -2],[0 0;-1 1],[NaN 1;0 0]}
                sys.Pi = G{1};
                tc.verifyError(@() mvst_solve_average(sys),'mvst:solve_average:generator');
            end
        end
    end
end
