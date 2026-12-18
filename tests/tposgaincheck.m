classdef tposgaincheck < matlab.unittest.TestCase
%TPOSGAINCHECK  Feedthrough and switch conditions for positive systems.
    methods (Test)
        function directTerms(tc)
            % For identical modes the impulse response has mass 1+2.
            s = struct('A',{{-1,-1}},'Bw',1,'C',1,'Dw',2);
            for nm = {'L1','Linf'}
                r = mvst_pos_gain(s,struct('norm',nm{1}));
                tc.verifyEqual(r.gamma,3,'AbsTol',1e-6);
                sd = struct('A',0,'Bw',1,'C',1,'Dw',2);
                r = mvst_pos_gain(sd,struct('class','dt','norm',nm{1}));
                tc.verifyEqual(r.gamma,3,'AbsTol',1e-6);
                sm = s;
                sm.Pi = [-1 1;1 -1];
                sm.Dw = {2,2};
                r = mvst_pos_gain(sm,struct('norm',nm{1}));
                tc.verifyEqual(r.gamma,3,'AbsTol',1e-6);
            end
        end
        function rectangularFeedthrough(tc)
            % A zero dynamic response leaves only the matrix norm of Dw.
            F = [1 2 3;4 5 6];
            s = struct('A',{{-1,-1}},'Bw',[0 0 0],'C',[1;1],'Dw',{{F,0}});
            r = mvst_pos_gain(s,struct('norm','L1'));
            tc.verifyEqual(r.gamma,norm(F,1),'AbsTol',1e-6);
            r = mvst_pos_gain(s,struct('norm','Linf'));
            tc.verifyEqual(r.gamma,norm(F,inf),'AbsTol',1e-6);
            s.Dw = F.';
            tc.verifyError(@() mvst_pos_gain(s,struct('norm','L1')), ...
                           'mvst:pos:feedthrough');
        end
        function alternatingModes(tc)
            tc.requireSolver();
            % A unit impulse just before the switch to mode 2 gives
            % output mass (1-exp(-1))*sum_{k>=0} exp(-2*k).
            % Unit forcing gives the same limiting peak at this switch.
            s = struct('A',{{-1,-1}},'E',{{1,0}},'C',{{0,1}});
            for nm = {'L1','Linf'}
                opts = struct('norm',nm{1},'dwell','constant','Tbar',1,'deg',2);
                r = mvst_pos_gain(s,opts);
                tc.assertTrue(r.feas);
                tc.verifyGreaterThanOrEqual(r.gamma,1/(1+exp(-1))-1e-6);
                tc.verifyLessThanOrEqual(r.gamma,1+1e-6);
                tc.checkSwitch(r,1);
            end
        end
        function rangeAndMinimum(tc)
            tc.requireSolver();
            s = struct('A',{{-1,-1}},'Bw',{{1,0}},'C',{{0,1}},'Dw',{{2,0}});
            % For L1 the impulse in mode 1 has a direct contribution of 2.
            for family = {'range','min'}
                opts = struct('norm','L1','dwell',family{1},'Tmin',0.5,'Tmax',1,'deg',2);
                r = mvst_pos_gain(s,opts);
                tc.assertTrue(r.feas);
                tc.verifyGreaterThanOrEqual(r.gamma,2+1/(1+exp(-1))-1e-6);
                for theta = [0.5 0.75 1]
                    tc.checkSwitch(r,theta);
                end
                if strcmp(family{1},'min')
                    tc.verifyEqual(r.weights{1}(2),r.weights{1}(0.5));
                end
            end
        end
        function impulsiveDirectTerm(tc)
            tc.requireSolver();
            s = struct('A',-1,'Bw',1,'C',1,'Dw',2,'J',1,'Cd',0);
            r = mvst_pos_gain(s,struct('norm','Linf','dwell','min','Tmin',1,'deg',2));
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.gamma,3,'AbsTol',1e-5);
            tc.verifyEqual(r.weights(2),1,'AbsTol',1e-5);
        end
        function infeasibleFrozenFlow(tc)
            tc.requireSolver();
            % The frozen inequality would require lambda + 1 <= 0.
            s = struct('A',{{1,1}},'E',1,'C',1);
            r = mvst_pos_gain(s,struct('norm','L1','dwell','min','Tmin',1,'deg',2));
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.gamma);
            tc.verifyEmpty(r.weights);
        end
    end
    methods (Access=private)
        function requireSolver(tc)
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
        end
        function checkSwitch(tc,r,t)
            for i = 1:2
                gap = r.weights{i}(t)-r.weights{3-i}(0);
                if strcmp(r.norm,'l1')
                    tc.verifyGreaterThanOrEqual(gap,-1e-6);
                else
                    tc.verifyLessThanOrEqual(gap,1e-6);
                end
            end
        end
    end
end
