classdef tposcostate < matlab.unittest.TestCase
%TPOSCOSTATE  Independent checks of adjoint timing, costs and feedback.

    methods (TestClassSetup)
        function addpaths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root); addpath(fullfile(root,'lib'));
        end
    end

    methods (Test)
        function singularFinite(tc)
            % x1(t)=1+t, x2(t)=1. Integral of x1 from 0 to 2 is 4.
            s = struct('A',[0 1;0 0]);
            o = struct('mode','finite','q',[1;0],'T',2,'x0',[1;1]);
            r = mvst_pos_oc(s,o);
            tc.verifyEqual(r.p([0 1 2]),[2 1 0;2 0.5 0],'AbsTol',1e-12);
            tc.verifyEqual(r.Jopt,4,'AbsTol',1e-12);
        end

        function singularPeriodic(tc)
            % Each period contributes (2+3)x and halves the state.
            s = struct('A',0,'J',0.5);
            o = struct('mode','dwell','Tp',2,'q',1,'qd',3,'x0',2);
            r = mvst_pos_oc(s,o);
            tc.verifyEqual(r.p([0 1 2]),[10 9 8],'AbsTol',1e-12);
            tc.verifyEqual(r.Jopt,20,'AbsTol',1e-12);
            s.J = 1;
            tc.verifyError(@() mvst_pos_oc(s,o),'mvst:pos:ocperiodic');
        end

        function finiteReset(tc)
            % p(0.35+)=2, p(0.35-)=0.5*2+3=4, even off the grid.
            o = struct('mode','finite','T',1,'tk',0.35,'ngrid',4, ...
                'qT',2,'qd',3,'x0',1);
            r = mvst_pos_oc(struct('A',0,'J',0.5),o);
            tc.verifyEqual(r.p([0.349999 0.35 0.350001]),[4 2 2],'AbsTol',1e-12);
            tc.verifyEqual(r.Jopt,4,'AbsTol',1e-12);
            o.tk = [0.35 0.35];
            tc.verifyError(@() mvst_pos_oc(struct('A',0),o),'mvst:pos:ocdata');
        end

        function nonautonomousFinite(tc)
            % A(t)=-t and q(t)=t give p(t)=1-exp((t^2-1)/2).
            o = struct('mode','finite','q',@(t) t,'T',1);
            r = mvst_pos_oc(struct('A',@(t) -t),o);
            t = [0 0.5 1];
            tc.verifyEqual(r.p(t),1-exp((t.^2-1)/2),'AbsTol',1e-8);
        end

        function bangbangReset(tc)
            % sigma=1 before the reset and -1 after it.
            s = struct('A',0,'Bc',1,'J',0.5);
            o = struct('mode','bangbang','T',1,'tk',0.35,'ngrid',2, ...
                'qT',2,'qd',3,'rc',-3,'ubc',2,'x0',1);
            r = mvst_pos_oc(s,o);
            tc.verifyEqual(r.Kc(0.34),0);
            tc.verifyEqual(r.Kc(0.35),2);
            tc.verifyEqual(r.Jopt,4-2*0.65,'AbsTol',1e-12);
            o.rd = -1;
            tc.verifyError(@() mvst_pos_oc(s,o),'mvst:pos:ocunsupported');
        end

        function stateTiming(tc)
            % With Bc=0, p(t)=1-t. The minimum legal grid has two points.
            s = struct('A',0,'Bc',0,'Ec',1);
            o = struct('mode','stateconstr','q',1,'T',1,'ngrid',2);
            r = mvst_pos_oc(s,o);
            tc.verifyEqual(r.p([0 0.25 1]),[1 0.75 0],'AbsTol',1e-9);
            tc.verifyEqual(r.p(0),r.p0,'AbsTol',1e-12);
            o.tk = 0.4;
            tc.verifyError(@() mvst_pos_oc(s,o),'mvst:pos:ocunsupported');
        end

        function stateFeedbackSign(tc)
            % xdot=u and |u|<=x. For rc=-0.25, the sign changes in time.
            s = struct('A',0,'Bc',1,'Ec',1);
            o = struct('mode','stateconstr','q',1,'rc',-0.25,'T',1,'x0',1);
            r = mvst_pos_oc(s,o);
            tc.verifyEqual(r.Kc(0),1);
            tc.verifyEqual(r.Kc(1),-1);
            % In backward time s, p'=1-|p-0.25|, with switch at log(4/3).
            tc.verifyEqual(r.Jopt,1.25-exp(log(4/3)-1),'AbsTol',1e-7);
        end
    end
end
