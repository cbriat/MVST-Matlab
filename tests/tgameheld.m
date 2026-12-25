classdef tgameheld < matlab.unittest.TestCase
    %TGAMEHELD  Complete sampling periods and joint moment stability.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function escapeAndStableRoot(tc)
            % p=q*y at gamma=sqrt(q)/2 gives y'=1-2*y+4*y^2.
            % The first pole is at 2*pi/(3*sqrt(3)), during period 25.
            for q = [1e-12 1 1e12]
                o = mvst_game_sd_held(-1,0,1,q,1,sqrt(q)/2,.05,[],100);
                tc.verifyFalse(o.ok);
                tc.verifyEqual(o.N,24);
                g = 1.2;
                a = mvst_game_sd_held(-1,0,1,q,1,g*sqrt(q),.05);
                tc.assertTrue(a.ok);
                p = g^2*(1-sqrt(1-g^(-2)));
                tc.verifyEqual(a.S/q,p,'AbsTol',1e-8);
                tc.verifyEqual(a.jointRadius,exp(.1*(-1+p/g^2)),'AbsTol',1e-8);
                tc.verifyLessThanOrEqual(a.correction,1e-10);
            end
        end
        function weakDirection(tc)
            o = mvst_game_sd_held(diag([-100 -1]),zeros(2,1),[0;1], ...
                diag([1 1e-16]),1,5e-9,.05,[],100);
            tc.verifyFalse(o.ok);
            % Rotate the modes. Equal diagonal entries can hide a small weight.
            q = 2^(-43);
            A = [-50.5 -49.5;-49.5 -50.5];
            Q = [1+q 1-q;1-q 1+q]/2;
            a = mvst_game_sd_held(A,zeros(2,1),[1;-1],Q,1,2^(-22),.05,[],100);
            tc.verifyFalse(a.ok);
            b = mvst_game_sd_held(A,zeros(2,1),[1;-1],Q,1,1.2*sqrt(2*q),.05,[],600);
            tc.verifyTrue(b.ok);
        end
        function marginal(tc)
            % At both levels the limiting joint moment multiplier is one.
            for D = [0 2]
                o = mvst_game_sd_held(-1,0,1,1,1,1+D/2,1,D,600,1e-5);
                tc.verifyFalse(o.ok);
            end
            a = mvst_game_sd_held(-1,0,1,1,1,2.1,1,2);
            tc.assertTrue(a.ok);
            % The smaller root solves 9*p^2-(4+2*g^2)*p+g^2=0.
            p = min(roots([9 -(4+2*2.1^2) 2.1^2]));
            k = p/(2.1^2-4*p);
            tc.verifyEqual(a.jointRadius,exp(2*(k-1)+4*k^2),'AbsTol',1e-8);
            tc.verifyEqual(a.controlRadius,exp(-1),'AbsTol',1e-12);
        end
        function pivotMargin(tc)
            % With Bw=0 the limiting p is 1/2 for both trials.
            a = mvst_game_sd_held(-1,0,0,1,1,1,1,sqrt(2*(1-1e-6)));
            tc.verifyFalse(a.ok);
            tc.verifyEqual(a.reason,'isaacs_flow');
            b = mvst_game_sd_held(-1,0,0,1,1,1,1,sqrt(2*(1-1e-4)));
            tc.assertTrue(b.ok);
            tc.verifyEqual(b.thetaMin,1e-4,'AbsTol',1e-8);
        end
        function zeroCost(tc)
            o = mvst_game_sd_held(-1,0,1,0,1,1,.05);
            tc.assertTrue(o.ok);
            tc.verifyEqual([o.S o.jumpRes o.correction],[0 0 0]);
            tc.verifyEqual(o.jointRadius,exp(-.1),'AbsTol',1e-10);
            a = mvst_game_sd_held(0,0,1,0,1,1,.05);
            tc.verifyFalse(a.ok);
        end
        function bisection(tc)
            % The infimum is sqrt(q). A finite iteration limit can raise
            % the smallest numerically accepted level.
            [hi,lo,o] = mvst_game_gamma_sd_held(-1,0,1,1e-12,1,1,[],1e-4,2000);
            tc.verifyGreaterThan(hi,1e-6);
            tc.verifyLessThan(hi,1.001e-6);
            tc.verifyLessThanOrEqual(hi-lo,1e-4*hi);
            tc.verifyTrue(o.ok);
            tc.verifyLessThan(o.jointRadius,1);
        end
        function flowExit(tc)
            % Rejected bisection trials must return a status even when
            % the solution approaches a singular pivot inside a period.
            for g = [1 1.15 1.3 1.375]
                o = mvst_game_sd_held([0 1;-1 -1],[0;1],[1;0],eye(2),1,g,.3,[.1;0],100);
                tc.verifyFalse(o.ok);
                tc.verifyTrue(ismember(o.reason,{'escape','isaacs_flow'}));
            end
        end
        function coordinates(tc)
            A = [0 1;-1 -1]; B = [0;1]; E = [1;0]; D = .1*E;
            g = 1.664051513671875;
            o = mvst_game_sd_held(A,B,E,eye(2),1,g,.3,D);
            tc.assertTrue(o.ok);
            tc.verifyEqual(o.jointRadius,.69063695003,'AbsTol',1e-8);
            tc.verifyEqual(o.Ku,[-.7924913694 -.9428627509],'AbsTol',1e-8);
            R = [2 1;0 .5]; T = blkdiag(R,3);
            a = mvst_game_sd_held(R\(A*R),R\(3*B),R\(.4*E),R.'*R,9,.4*g,.3,R\(.4*D));
            tc.assertTrue(a.ok);
            tc.verifyEqual(a.Ku,o.Ku*R/3,'AbsTol',1e-8);
            tc.verifyEqual(a.Kw0,o.Kw0*T/.4,'AbsTol',1e-8);
            tc.verifyEqual(a.S,R.'*o.S*R,'AbsTol',1e-8);
            tc.verifyEqual(a.Pplus,T.'*o.Pplus*T,'AbsTol',1e-8);
            tc.verifyEqual(a.Pminus,T.'*o.Pminus*T,'AbsTol',1e-8);
            tc.verifyEqual(a.Shist(:,:,1),R.'*o.Shist(:,:,1)*R,'AbsTol',1e-8);
            tc.verifyEqual(a.Ptau([1 end],:),[a.Pminus(:).';a.Pplus(:).'],'AbsTol',1e-12);
            tc.verifyEqual(a.jointRadius,o.jointRadius,'AbsTol',1e-8);
        end
    end
end
