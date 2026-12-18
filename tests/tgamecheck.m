classdef tgamecheck < matlab.unittest.TestCase
    %TGAMECHECK  Analytical checks for continuous and held-input games.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function slowPlant(tc)
            % The uncontrolled transfer function is 1/(s+0.001).
            [g,p,i] = mvst_game_gamma_ct(-0.001,0,1,1,1,0.1);
            tc.verifyGreaterThan(g,1000);
            tc.verifyLessThan(g,1000.002);
            tc.verifyLessThan(abs(1-0.002*p+(p/g)^2),1e-9);
            tc.verifyLessThan(-0.001+p/g^2,0);
            tc.verifyEqual(i.mode,'algebraic');
        end
        function smallLevel(tc)
            [g,p] = mvst_game_gamma_ct(-1,0,0.01,1,1);
            tc.verifyEqual(g,0.01,'RelTol',2e-6);
            tc.verifyLessThan(abs(1-2*p+(.01*p/g)^2),1e-9);
        end
        function diffusionOnly(tc)
            [g,p,i] = mvst_game_gamma_ct(-1,0,0,1,1,30,{},1);
            tc.verifyEqual(g,sqrt(0.5),'RelTol',2e-6);
            tc.verifyEqual(p,0.5,'AbsTol',1e-10);
            tc.verifyGreaterThan(i.thetaMin,0);
        end
        function uncontrolledMode(tc)
            tc.verifyError(@() mvst_game_gamma_ct(1,0,1,1,1),'mvst:game_gamma_ct:nohi');
        end
        function finiteHorizon(tc)
            state = warning('off','mvst:game_gamma_ct:finite');
            cleanup = onCleanup(@() warning(state)); %#ok<NASGU>
            [g,~,i] = mvst_game_gamma_ct(@(t) 0,0,1,1,1,1,{},[],1e-4);
            tc.verifyEqual(i.mode,'finite');
            % Volterra integration on [0,1] has norm 2/pi.
            tc.verifyEqual(g,2/pi,'AbsTol',2e-4);
        end
        function heldIntegrator(tc)
            % A unit disturbance and zero initial state give x(t)=t up
            % to the first sample. Thus gamma is at least 4/sqrt(3).
            s = struct('A',0,'Bu',1,'Bw',1,'Q',1,'Ru',1,'Tbar',4);
            r = mvst_game_gamma(s,struct('class','sd','rtol',1e-3));
            tc.verifyGreaterThan(r.gammastar,4/sqrt(3));
            tc.verifyLessThan(r.gammastar,3.54);
            tc.verifyLessThan(abs(1+4*r.info.Ku),1);
            % Independent Hamiltonian propagation through a full period.
            A = [0 1;0 0]; G = diag([r.gammastar^(-2) 0]);
            V = expm(4*[-A -G;eye(2) A.'])*[eye(2); diag([r.P 0])];
            P = V(3:4,:)/V(1:2,:);
            tc.verifyEqual(P,r.info.Pplus,'RelTol',1e-6);
            tc.verifyEqual(P(1,1)-P(1,2)^2/P(2,2),r.P,'AbsTol',1e-7);
        end
        function sampledObject(tc)
            S = mvst.System.sampled(-1,1,1,1,'Q',1,'R',1,'Bw',0);
            r = S.gamegamma(struct('rtol',1e-3));
            tc.verifyEqual(r.method,'sd');
            tc.verifyLessThan(r.gammastar,1e-6);
        end
        function unsupportedChannels(tc)
            s = struct('A',0,'Bu',1,'Bw',1,'Q',1,'Ru',1,'S',0.1);
            tc.verifyError(@() mvst_game_gamma(s),'mvst:game_gamma:ct');
            s.Tbar = 1;
            tc.verifyError(@() mvst_game_gamma(s),'mvst:game_gamma:sd');
            s.S = 0; s.Dwc = reshape([0.1 0.2],1,1,2);
            tc.verifyError(@() mvst_game_gamma(s),'mvst:game_gamma:sd');
        end
        function unsupportedReset(tc)
            S = mvst.System.sampled(-1,1,2,1,'Q',1,'R',1,'Bw',1);
            tc.verifyError(@() S.gamegamma(),'mvst:game_gamma:sd');
        end
    end
end
