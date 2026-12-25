classdef tocdwell < matlab.unittest.TestCase
%TOCDWELL  Unit tests for the causal minimum / range dwell-time optimal-control
%   engine MVST_OC_DWELL (Chapter "Linear Cost", Section sec:OC:dwell): the
%   timer-dependent Riccati equation with the minimum dwell-time condition
%   or the relaxed range inequality, and the average-cost bounds th:IMP:AC:dwell:MDT /
%   th:IMP:AC:dwell:RDT.  These modes are ODE / Riccati (no SOS), so the suite
%   runs on the core library alone.
%
%   Checks:
%     * CARE limit: as Tmin -> inf (constant data) the certificate P_s(0)
%       approaches the algebraic I-GRE solution MVST_CARE_CT;
%     * monotonicity: the certified cost bound <P_s(0),X10> is non-increasing
%       in the minimum dwell-time;
%     * feasibility pattern: the LMI at Tmin holds for the classic
%       MDT scenario (expansive reset) and fails for a
%       contractive reset whose frozen tail cannot dissipate;
%     * simulated costs for minimum and range dwell-time;
%     * timer-dependent flow data and gains, and average costs for a given
%       distribution of inter-jump times.

    properties (Constant)
        tol = 1e-4;
    end

    methods (TestClassSetup)
        function addpaths(~)
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            addpath(root); addpath(fullfile(root,'lib'));
        end
    end

    methods (Test)

        function careLimit(tc)
            [md,jump] = sys();
            Pinf = mvst_care_ct(md);
            r = mvst_oc_dwell(md, jump, struct('dwell','min','Tmin',30));
            tc.verifyLessThan(norm(r.P0 - Pinf,'fro'), 1e-5);
        end

        function constantMode(tc)
            % Independent values from the Hamiltonian matrix exponential
            % over one period and the discrete jump Riccati equation.
            [md,jump] = sys();
            P = [0.533836321957 0.124321712366; 0.124321712366 0.531688659360];
            Kd = [-0.097399725413 -0.416550966369];
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',2,'X10',eye(2));
                for data = {md,@(~) md}
                    r = mvst_oc_dwell(data{1},jump,opts);
                    tc.assertTrue(r.feas);
                    tc.verifyEqual(r.P0,P,'AbsTol',1e-7);
                    tc.verifyEqual(r.Jbound,trace(P),'AbsTol',1e-7);
                    tc.verifyEqual(r.Kc(0),-P(2,:),'AbsTol',1e-7);
                    if strcmp(kind{1},'min')
                        tc.verifyEqual(r.Kd,Kd,'AbsTol',1e-7);
                        tc.verifyEqual(r.Kc(2),r.Kc(1),'AbsTol',1e-9);
                    else
                        tc.verifyEqual(r.Kd(2),Kd,'AbsTol',1e-7);
                    end
                end
            end
        end

        function timerDependentCost(tc)
            % P' = 2P - (2-tau), P(1) = 1. The reset sends x to zero.
            md = @(tau) mvst_mode(-1,0,2-min(tau,1),1);
            P = @(tau) 0.75-0.5*tau+0.75*exp(-2*(1-tau));
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1.1,'X10',1);
                r = mvst_oc_dwell(md,scalar_jump(),opts);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.P0,P(0),'AbsTol',1e-7);
                tc.verifyEqual(r.Jbound,P(0),'AbsTol',1e-7);
                tc.verifyEqual(r.Pfun(0),P(0),'AbsTol',1e-7);
                tc.verifyEqual(r.Pfun(0.5),P(0.5),'AbsTol',tc.tol);
                tc.verifyEqual(r.Pfun(1),1,'AbsTol',1e-7);
            end
        end

        function timerDependentGain(tc)
            % With Q = 2+B^2, P = 1 and Kc = -B throughout the interval.
            b = @(tau) 1-min(tau,1);
            md = @(tau) mvst_mode(-1,b(tau),2+b(tau)^2,1);
            jump = scalar_jump();
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1.1,'X10',1);
                r = mvst_oc_dwell(md,jump,opts);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.Jbound,1,'AbsTol',1e-7);
                for tau = [0 0.4 1 1.05]
                    tc.verifyEqual(r.Kc(tau),-b(tau),'AbsTol',1e-7);
                end
                tc.verifyEqual(worst_cost(md,jump,r,1,1,1,1),1,'AbsTol',1e-6);
            end
        end

        function rangeGainAfterTmin(tc)
            b = @(tau) max(tau-1,0);
            md = @(tau) mvst_mode(-1,b(tau),2+b(tau)^2,1);
            jump = scalar_jump();
            opts = struct('dwell','range','Tmin',1,'Tmax',2,'X10',1);
            r = mvst_oc_dwell(md,jump,opts);
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.Jbound,1,'AbsTol',1e-7);
            for tau = [1 1.5 2]
                tc.verifyEqual(r.Kc(tau),-b(tau),'AbsTol',1e-7);
            end
            tc.verifyEqual(worst_cost(md,jump,r,1,2,1,3),1,'AbsTol',1e-6);
        end

        function mdtMonotoneAndFeasible(tc)
            [md,jump] = sys(); Ts = [0.3 0.6 1 2 4]; Jb = zeros(size(Ts));
            for i = 1:numel(Ts)
                r = mvst_oc_dwell(md, jump, struct('dwell','min','Tmin',Ts(i),'X10',eye(2)));
                tc.verifyTrue(r.feas);
                Jb(i) = r.Jbound;
            end
            tc.verifyTrue(all(diff(Jb) <= 1e-6));       % non-increasing in Tmin
        end

        function contractiveJumpInfeasible(tc)
            % A contractive reset's frozen tail cannot dissipate: (iii) fails.
            [md,~] = sys();
            jc = struct('J',0.6*eye(2),'Bd',[0;1],'Qd',0.05*eye(2),'Rd',1);
            r = mvst_oc_dwell(md, jc, struct('dwell','min','Tmin',1));
            tc.verifyFalse(r.feas);
            tc.verifyEqual(r.status,'violated');
            tc.verifyGreaterThan(r.lmiMDT, 1e-6);       % free-phase inequality violated
        end

        function lostRunningCost(tc)
            % A constant moment and a flow cost of 1e-20 give cost 11 at
            % the first reset at 1e21. Adding 1e-20 to -1 loses the cost.
            md = mvst_mode(-0.5,0,1e-20,1,'Ac',1);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1e21,'X10',1);
                check_unresolved(tc,md,scalar_jump(),opts);
            end
        end

        function crossWeightCancellation(tc)
            % In exact arithmetic Q-S^2 = 7/16. In double precision the
            % product S^2 rounds to Q. The unit-period cost is 23/16.
            S = 2^26+0.75;
            Q = 2^52+3*2^25+1;
            md = mvst_mode(0,0,Q,1,'S',S);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1,'X10',1);
                check_unresolved(tc,md,scalar_jump(),opts);
                r = mvst_oc_dwell(md,scalar_jump(),opts);
                tc.verifyEqual(r.status,'inconclusive');
            end
        end

        function roundedProduct(tc)
            % The exact moment grows at rate d^2. The product (1+d)^2
            % rounds to 1+2*d, and the computed rate vanishes.
            d = 2^-27;
            md = mvst_mode(-0.5-d,0,0,1,'Ac',1+d);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',2^54,'X10',1);
                check_unresolved(tc,md,scalar_jump(),opts);
            end
        end

        function diffusionOrder(tc)
            % The drift cancels the unit diffusion channel. The other
            % channel makes the moment grow by exp(10) at time 1e21.
            for c = {[1e-10 1],[1 1e-10]}
                md = mvst_mode(-0.5,0,0,1,'Ac',reshape(c{1},1,1,2));
                opts = struct('dwell','min','Tmin',1,'X10',1);
                check_unresolved(tc,md,scalar_jump(),opts);
                r = mvst_oc_dwell(md,scalar_jump(),opts);
                tc.verifyGreaterThan(r.lmiMDT,0);
            end
        end

        function cancellationInOneState(tc)
            % Only the first coordinate has constant second moment.
            % A nonzero derivative in the other coordinate must not
            % conceal the cost in this direction.
            md = mvst_mode(diag([-0.5,-1e-21]),zeros(2,1), ...
                diag([1e-20,1e-21]),1,'Ac',diag([1 0]));
            jump = struct('J',zeros(2),'Bd',zeros(2,1),'Qd',eye(2),'Rd',1);
            opts = struct('dwell','range','Tmin',1,'Tmax',1e21,'X10',diag([1 0]));
            r = mvst_oc_dwell(md,jump,opts);
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.Jbound);
            tc.verifyGreaterThan(r.lmiRDT,9.99);
        end

        function vanishingTerminalWeight(tc)
            % The integral is 1/7 even though Q and P vanish at Tmin.
            md = @(t) mvst_mode(0,0,max(1-t,0)^6,1);
            jump = scalar_jump();
            jump.Qd = 0;
            r = mvst_oc_dwell(md,jump,struct('dwell','min','Tmin',1,'X10',1));
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.status,'passed');
            tc.verifyEqual(r.Jbound,1/7,'RelTol',1e-7);
        end

        function sensitivityAndStatus(tc)
            % Exact P = 1. Perturbations are amplified by about 1e10.
            a = 1e-10;
            md = mvst_mode(-a/2,0,a,1);
            jump = struct('J',1,'Bd',0,'Qd',0,'Rd',1);
            opts = struct('dwell','min','Tmin',1,'X10',1);
            r = mvst_oc_dwell(md,jump,opts);
            tc.verifyEqual(r.status,'inconclusive');
            check_unresolved(tc,md,jump,opts);
            opts.maxit = 1;
            r = mvst_oc_dwell(mvst_mode(-1,0,1,1),scalar_jump(),opts);
            tc.verifyEqual(r.status,'inconclusive');
            tc.verifyEmpty(r.Jbound);
        end

        function jumpCancellation(tc)
            % At time 21 the state just before the reset is one.
            % The running cost is one and the returned gain costs two at the jump.
            s = @(t) max(1-t,0);
            A = @(t) 1-42*s(t);
            md = @(t) mvst_mode(A(t),0,2*s(t)-2*A(t)*s(t)^2,1);
            jump = struct('J',2^30,'Bd',2^30,'Qd',1,'Rd',1);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1.1,'X10',1);
                r = mvst_oc_dwell(md,jump,opts);
                tc.verifyFalse(r.feas);
                tc.verifyEmpty(r.Jbound);
                tc.verifyEmpty(r.rho);
                tc.verifyEqual(r.status,'violated');
                tc.verifyEqual(r.Pfun(1),2,'AbsTol',1e-10);
                if strcmp(kind{1},'min')
                    tc.verifyEqual(r.Kd,-1,'AbsTol',1e-12);
                    tc.verifyEqual(r.lmiMDT,4,'AbsTol',1e-9);
                else
                    tc.verifyEqual(r.lmiRDT,2*(1-exp(-0.2)),'AbsTol',1e-7);
                end
            end
        end

        function neutralFlow(tc)
            % The state moment is exp(2*A*t). The total costs are Inf and
            % 100, although the first change from P = 1 is at most 1e-10.
            jump = struct('J',1,'Bd',0,'Qd',0,'Rd',1);
            for A = [0 -5e-13]
                md = mvst_mode(A,0,1e-10,1);
                for kind = {'min','range'}
                    opts = struct('dwell',kind{1},'Tmin',1,'Tmax',1,'X10',1);
                    check_unresolved(tc,md,jump,opts);
                end
            end
        end

        function neutralStochasticFlow(tc)
            % Each noise term cancels the drift in the second moment.
            % Equal scheduled intervals isolate the period map test.
            jump = struct('J',1,'Bd',0,'Qd',0,'Rd',1);
            opts = struct('dwell','range','Tmin',1,'Tmax',1,'X10',1);
            md = mvst_mode(-0.5,0,1e-10,1,'Ac',1);
            check_unresolved(tc,md,jump,opts);
            md = mvst_mode(-1.5,0,1e-10,1,'Jf',2,'lamf',1);
            check_unresolved(tc,md,jump,opts);
        end

        function smallPeriodExpansiveJump(tc)
            % The exact map is P -> a*P+b. The free-phase inequality
            % holds strictly at the initial iterate, yet the true value
            % b/(1-a) is close to 100. Use the stored reset in computing a.
            T = 1e-4;
            md = mvst_mode(-1,0,1e-6,1);
            jump = struct('J',exp(T-5e-13),'Bd',0,'Qd',0,'Rd',1);
            gap = -expm1(2*(log(jump.J)-T));
            b = -md.Q*expm1(-2*T)/2;
            tc.assertGreaterThan(gap,0);
            tc.assertGreaterThan(b/gap,90);
            tc.assertLessThan(abs(b-gap),1e-10);
            tc.assertLessThan(md.Q-2*jump.J^2,-1);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',T,'Tmax',T,'X10',1);
                check_unresolved(tc,md,jump,opts);
            end
        end

        function smallFreePhaseViolation(tc)
            % Reset to zero, so the period map is constant. G(Pm) = 1e-7
            % at Pm = 1. A longer first interval increases the cost.
            md = mvst_mode(-1,0,2+1e-7,1);
            opts = struct('dwell','min','Tmin',1,'X10',1);
            check_unresolved(tc,md,scalar_jump(),opts);
        end

        function smallRangeViolation(tc)
            % P = 1 up to Tmin. At 1+s the jump inequality fails by
            % 1e-7*(exp(2*s)-1-2*s)/4, about 1.10e-7 at Tmax.
            md = @(t) mvst_mode(-1,0,2+1e-7*max(t-1,0),1);
            opts = struct('dwell','range','Tmin',1,'Tmax',2,'X10',1);
            check_unresolved(tc,md,scalar_jump(),opts);
        end

        function smallExactCost(tc)
            % The unique profile is P = c for every timer value.
            c = 1e-10;
            md = mvst_mode(-1,0,2*c,1);
            jump = scalar_jump();
            jump.Qd = c;
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',2,'X10',1, ...
                    'mode','average','W',1,'ngrid',31);
                r = mvst_oc_dwell(md,jump,opts);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.P0,c,'RelTol',1e-7);
                tc.verifyEqual(r.Jbound,c,'RelTol',1e-7);
                tc.verifyEqual(r.rho,c,'RelTol',1e-7);
            end
        end

        function mixedExactEquality(tc)
            % At P = 1 the flow pivot and cross term are both 5/4.
            % G(1) = 0 and the jump value is 1/2 + 1 - 1/2 = 1.
            md = mvst_mode(-1,1,45/16,1,'Ac',1/4,'Bc',1/2,'S',1/8, ...
                'Jf',2,'lamf',1/8);
            jump = struct('J',1,'Bd',1,'Qd',1/2,'Rd',1);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',2,'X10',1, ...
                    'mode','average','W',1,'ngrid',31);
                r = mvst_oc_dwell(md,jump,opts);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.Jbound,1,'AbsTol',1e-8);
                tc.verifyEqual(r.rho,1,'AbsTol',1e-8);
                tc.verifyEqual(r.Kc(0.5),-1,'AbsTol',1e-8);
                if strcmp(kind{1},'min'); Kd = r.Kd; else; Kd = r.Kd(2); end
                tc.verifyEqual(Kd,-0.5,'AbsTol',1e-8);
            end
        end

        function singularStateWeight(tc)
            % The second state decays and has zero cost, so P is singular.
            P = diag([1 0]);
            md = mvst_mode(-eye(2),zeros(2,1),2*P,1);
            jump = struct('J',zeros(2),'Bd',zeros(2,1),'Qd',P,'Rd',1);
            for kind = {'min','range'}
                opts = struct('dwell',kind{1},'Tmin',1,'Tmax',2,'X10',eye(2));
                r = mvst_oc_dwell(md,jump,opts);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.P0,P,'AbsTol',1e-8);
                tc.verifyEqual(r.Jbound,1,'AbsTol',1e-8);
            end
        end

        function mdtSoundness(tc)
            [md,jump] = sys();
            r = mvst_oc_dwell(md, jump, struct('dwell','min','Tmin',1,'X10',eye(2)));
            x0 = [1;-0.5]; bound = x0.'*r.P0*x0;
            worst = worst_cost(md, jump, r, 1, 1, x0, 40);
            tc.verifyLessThanOrEqual(worst, bound + 1e-3);   % J <= <P_s(0),X10>
        end

        function rdtSoundness(tc)
            [md,jump] = sys();
            r = mvst_oc_dwell(md, jump, struct('dwell','range','Tmin',1,'Tmax',2,'X10',eye(2)));
            tc.verifyTrue(r.feas);
            x0 = [1;-0.5]; bound = x0.'*r.P0*x0;
            worst = worst_cost(md, jump, r, 1, 2, x0, 40);
            tc.verifyLessThanOrEqual(worst, bound + 1e-3);
        end

        function rdtFamilyCheckHolds(tc)
            % Check the jump inequality P_s(theta) >= Pm on the timer grid.
            [md,jump] = sys();
            r = mvst_oc_dwell(md, jump, struct('dwell','range','Tmin',1,'Tmax',2,'X10',eye(2)));
            tc.verifyTrue(r.feas);
            tc.verifyLessThanOrEqual(r.lmiRDT, 1e-6);
        end

        function rdtNonMonotoneCaught(tc)
            % A large cost inside the interval drives P_s(theta) below Pm.
            % The grid check must detect this violation.
            A = [-1 0.5;0 -0.8]; B = [0;1]; R = 1;
            qf = @(t) 1 + 40*(t > 1.3 & t < 1.65);      % cost spike mid-window
            md = @(t) mvst_mode(A, B, qf(t)*eye(2), R);
            jump = struct('J',1.2*eye(2),'Bd',[0;1],'Qd',0.05*eye(2),'Rd',1);
            r = mvst_oc_dwell(md, jump, struct('dwell','range','Tmin',1,'Tmax',2,'X10',eye(2)));
            tc.verifyFalse(r.feas);
            tc.verifyGreaterThan(r.lmiRDT, 1e-6);       % interior violation caught
        end

        function averageMode(tc)
            [md,jump] = sys();
            r = mvst_oc_dwell(md, jump, struct('dwell','min','Tmin',1,'mode','average', ...
                    'W',eye(2),'Winf',eye(2),'Wjp',0.1*eye(2),'nu',0.8));
            tc.verifyTrue(r.feas);
            tc.verifyTrue(isfinite(r.rho) && r.rho > 0);
        end

        function rangeGrid(tc)
            % P = 1 - 0.005 sin^2(59*pi*(tau-1)) for tau >= 1.
            % Sampling at only 60 points would miss every violation.
            z = @(t) 59*pi*max(t-1,0);
            Q = @(t) 2-0.01*sin(z(t))^2+0.005*59*pi*sin(2*z(t));
            md = @(t) mvst_mode(-1,0,Q(t),1);
            r = mvst_oc_dwell(md,scalar_jump(),struct('dwell','range','Tmin',1,'Tmax',2));
            tc.verifyFalse(r.feas);
            tc.verifyGreaterThan(r.lmiRDT,0.0049);
        end

        function oscillatoryForcing(tc)
            % The forcing vanishes at all 200 equally spaced points on
            % each unit interval. The exact uniform average is 1/2.
            md = mvst_mode(-1,0,2,1);
            opts = struct('dwell','range','mode','average','Tmin',1,'Tmax',2, ...
                'W',@(t) sin(199*pi*t)^2);
            r = mvst_oc_dwell(md,scalar_jump(),opts);
            tc.verifyEqual(r.rho,0.5,'AbsTol',1e-6);
        end

        function averageRangeDensity(tc)
            % P = 1, W = 0, Wjp = 1, so rho = 1/E[Delta].
            md = mvst_mode(-1,0,2,1);
            opts = struct('dwell','range','mode','average','Tmin',1,'Tmax',2, ...
                'W',0,'Wjp',1,'ngrid',31,'mu',@(d) 2*(2-d));
            r = mvst_oc_dwell(md,scalar_jump(),opts);
            tc.assertTrue(r.feas);
            % E[Delta] = 4/3.
            tc.verifyEqual(r.rho,3/4,'AbsTol',1e-7);
            r = mvst_oc_dwell(md,scalar_jump(),rmfield(opts,'mu'));
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.rho,2/3,'AbsTol',1e-7);
            % For W(tau) = tau, the mean flow cost is E[Delta^2]/2 = 11/12.
            opts.W = @(tau) tau;
            opts.Wjp = 0;
            opts.nu = 3/4;
            r = mvst_oc_dwell(md,scalar_jump(),opts);
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.rho,11/16,'AbsTol',1e-5);
        end

        function inconsistentAverageData(tc)
            md = mvst_mode(-1,0,2,1);
            jump = scalar_jump();
            opts = struct('dwell','range','mode','average','Tmin',1,'Tmax',2, ...
                'W',0,'Wjp',1,'ngrid',31,'mu',@(d) 2*(2-d),'nu',2/3);
            tc.verifyError(@() mvst_oc_dwell(md,jump,opts),'mvst:ocdwell:rate');
            opts = rmfield(opts,'nu');
            opts.mu = @(d) 2;
            tc.verifyError(@() mvst_oc_dwell(md,jump,opts),'mvst:ocdwell:density');
            % Unit integral, negative near 1.
            opts.mu = @(d) 4*d-5;
            tc.verifyError(@() mvst_oc_dwell(md,jump,opts),'mvst:ocdwell:density');
            opts = rmfield(opts,'mu');
            opts.dwell = 'min';
            opts.nu = 1.1;
            tc.verifyError(@() mvst_oc_dwell(md,jump,opts),'mvst:ocdwell:rate');
        end

        function averageSinglePeriod(tc)
            md = mvst_mode(-1,0,2,1);
            opts = struct('dwell','range','mode','average','Tmin',1,'Tmax',1, ...
                'W',0,'Wjp',1,'ngrid',31);
            r = mvst_oc_dwell(md,scalar_jump(),opts);
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.rho,1,'AbsTol',1e-7);
            opts.W = 1;
            r = mvst_oc_dwell(md,scalar_jump(),opts);
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.rho,2,'AbsTol',1e-7);
        end

    end
end

% ======================================================================= %
function [md,jump] = sys()
% Classic MDT scenario: expansive reset stabilized by a minimum dwell-time.
    md = mvst_mode([-1 0.5;0 -0.8], [0;1], eye(2), 1);
    jump = struct('J',1.2*eye(2),'Bd',[0;1],'Qd',0.05*eye(2),'Rd',1);
end

function jump = scalar_jump()
    jump = struct('J',0,'Bd',0,'Qd',1,'Rd',1);
end

function check_unresolved(tc,md,jump,opts)
% Request both outputs in average mode. Neither may be returned when the
% numerical checks cannot establish the cost bound.
    opts.ngrid = 31;
    opts.W = 1;
    for mode = {'cost','average'}
        opts.mode = mode{1};
        r = mvst_oc_dwell(md,jump,opts);
        tc.verifyFalse(r.feas);
        tc.verifyEmpty(r.Jbound);
        tc.verifyEmpty(r.rho);
    end
end

function worst = worst_cost(md, jump, r, Tmin, Tmax, x0, ntrials)
% Largest cost in deterministic simulations with random inter-jump times.
    J = jump.J; Bd = jump.Bd; Qd = jump.Qd; Rd = jump.Rd;
    isRange = strcmp(r.dwell,'range');
    worst = 0; rng(7);
    oo = odeset('RelTol',1e-8,'AbsTol',1e-10);
    for t = 1:ntrials
        x = x0; Jc = 0;
        for k = 1:6
            D = Tmin + (Tmax-Tmin)*rand;
            [~,Y] = ode45(@(tau,y) flow(tau,y,md,r), [0 D], [x;0], oo);
            x = Y(end,1:end-1).'; Jc = Jc + Y(end,end);
            if isRange; Kd = r.Kd(D); else; Kd = r.Kd; end
            ud = Kd*x; Jc = Jc + x.'*Qd*x + ud.'*Rd*ud; x = J*x + Bd*ud;
        end
        worst = max(worst, Jc);
    end
end

function dy = flow(tau, y, md, r)
    if isa(md,'function_handle'); md = md(tau); end
    x = y(1:end-1); u = r.Kc(tau)*x;
    dy = [md.A*x + md.B*u; x.'*md.Q*x + 2*x.'*md.S*u + u.'*md.R*u];
end
