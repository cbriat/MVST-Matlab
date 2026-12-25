classdef tdissynfailure < matlab.unittest.TestCase
    %TDISSYNFAILURE  Numerical rejection must not produce a usable design.
    methods (TestClassSetup)
        function paths(tc)
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')~=0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
        end
    end
    methods (Test)
        function noUpperTrial(tc)
            % Uncontrollable unstable state with nonzero disturbance and output.
            s = struct('A0',1,'B0',0,'Bw',1,'C',1,'Du',0);
            r = mvst_dissyn_sos(s);
            tc.rejected(r);
            tc.verifyTrue(contains(r.info.gate.reason,'No upper trial'));
        end
        function failedSlack(tc)
            % The stable plant has exact gain 1.
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Du',0);
            r = mvst_dissyn_sos(s,struct('type','l2gain','gamma',.5), ...
                struct('type','arbitrary'),'feas');
            tc.rejected(r);
        end
        function positiveControl(tc)
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Du',0);
            r = mvst_dissyn_sos(s,struct('type','l2gain','gamma',2), ...
                struct('type','arbitrary'),'feas');
            tc.assertTrue(r.feas);
            tc.verifyEqual([r.gamma r.gammastar],[2 2]);
            tc.verifyTrue(r.info.gate.ok);
            tc.verifyGreaterThan(r.W(0),0);
            tc.verifyTrue(isfinite(r.K(0)));
        end
        function failedValidation(tc)
            % The transfer is zero but the uncontrollable state is unstable.
            s = struct('A0',1,'B0',0,'Bw',0,'C',0,'Du',0);
            r = mvst_dissyn_sos(s,struct('type','l2gain','gamma',2), ...
                struct('type','arbitrary'),'feas');
            tc.rejected(r);
        end
        function disturbanceDiffusion(tc)
            % With unit forcing the second moment tends to 3.
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1);
            d = struct('type','arbitrary');
            a = struct('type','l2gain','gamma',1.25);
            for name = {'Bwc','Dwc'}
                t = s;
                t.(name{1}) = 2;
                tc.rejected(mvst_dissyn_sos(t,a,d,'feas'));
                t.Ac = 0;
                tc.rejected(mvst_dissyn_sos(t,a,d,'feas'));
            end
            s.Bwc = 2;
            s.Dwc = {2};
            tc.rejected(mvst_dissyn_sos(s,a,d,'feas'));
            a.gamma = 3;
            r = mvst_dissyn_sos(s,a,d,'feas');
            tc.verifyTrue(r.feas);
        end
        function additionalChannel(tc)
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Ac',0,'Bc',0);
            s.Bwc = {0,2};
            a = struct('type','l2gain','gamma',1.25);
            tc.rejected(mvst_dissyn_sos(s,a,struct('type','arbitrary'),'feas'));
        end
        function invalidChannels(tc)
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Bwc',2,'Dwc',3);
            tc.verifyError(@() mvst_dissyn_sos(s),'mvst:dissyn:noiseConflict');
            t = struct('A',-1,'B',0,'Bw',1,'C',1,'Bwc',2,'Dwc',3);
            tc.verifyError(@() mvst_dissyn_sos(t),'mvst:dissyn:noiseConflict');
            s.Dwc = [];
            s.Bwc = [1 2];
            tc.verifyError(@() mvst_dissyn_sos(s),'mvst:dissyn:noiseSize');
        end
        function rangeJump(tc)
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'J',0.2,'Jw',0.1,'CJ',0.1);
            d = struct('type','range','Tmin',0.17,'Tmax',0.5,'deg',2);
            r = mvst_dissyn_sos(s,struct('type','l2gain','gamma',4),d,'feas');
            tc.verifyTrue(r.feas);
        end
        function originalJumpWeight(tc)
            % The jump would require S > 1e8 and S < 1 simultaneously.
            s = struct('A0',-1,'B0',0,'Bw',1,'C',1,'J',0,'Jw',2,'CJ',1e10);
            a = struct('type','qsr','Q',-1,'S',0,'R',4,'Qk',-1e-12,'Sk',0,'Rk',4);
            tc.rejected(mvst_dissyn_sos(s,a,struct('type','arbitrary'),'feas'));
        end
        function wrappedDisturbance(tc)
            md = mvst_mode(-1,0,1,1);
            md.Bw = 1;
            md.C = 1;
            md.Bwc = 2;
            a = struct('type','l2gain','gamma',1.25);
            d = struct('type','arbitrary');
            w = mvst_system(md);
            tc.rejected(mvst_dissyn_sos(md,a,d,'feas'));
            tc.rejected(mvst_dissyn_sos(w,a,d,'feas'));
            w.Dwc = {2};
            w.C = 1;
            a.gamma = 3;
            r = mvst_dissyn_sos(w,a,d,'feas');
            tc.assertTrue(r.feas);
            t = mvst_dissyn_sos(md,a,d,'feas');
            tc.assertTrue(t.feas);
            tc.verifyEqual(r.W(0),t.W(0),'AbsTol',1e-8);
        end
        function wrapperFields(tc)
            md = mvst_mode(-1,0,1,1);
            w = mvst_system(md);
            w.Bw = 1;
            w.C = 1;
            w.Dwc = 2;
            a = struct('type','l2gain','gamma',1.25);
            tc.rejected(mvst_dissyn_sos(w,a,struct('type','arbitrary'),'feas'));
        end
        function controlFeedthrough(tc)
            % With Du = 1 the gain K = -1 cancels the output.
            md = mvst_mode(-1,0,1,1);
            md.Bw = 1;
            md.C = 1;
            md.Du = 1;
            a = struct('type','l2gain','gamma',0.5);
            for s = {md,mvst_system(md)}
                r = mvst_dissyn_sos(s{1},a,struct('type','arbitrary'),'feas');
                tc.assertTrue(r.feas);
                tc.verifyLessThan(abs(1+r.K(0)),0.5);
            end
        end
        function jumpPorts(tc)
            a = struct('type','l2gain','gamma',2);
            d = struct('type','periodic','Tbar',0.5,'deg',0);
            md = mvst_mode(-1,0,1,1,'J',0.25);
            md.Bw = 1;
            md.C = 1;
            md.CJ = 0.1;
            md.Jw = 0.1;
            md.DJw = 3;
            for s = {md,mvst_system(md)}
                tc.rejected(mvst_dissyn_sos(s{1},a,d,'feas'));
            end
            md.DJw = 0;
            r = mvst_dissyn_sos(mvst_system(md),a,d,'feas');
            tc.assertTrue(r.feas);
            tc.verifyNotEmpty(r.KJ);
        end
        function conflictingWrapper(tc)
            md = mvst_mode(-1,0,1,1);
            md.C = 1;
            md.Bwc = 2;
            w = mvst_system(md);
            w.C = 0;
            tc.verifyError(@() mvst_dissyn_sos(w),'mvst:dissyn:modeConflict');
            w.C = 1;
            w.Dwc = 1;
            tc.verifyError(@() mvst_dissyn_sos(w),'mvst:dissyn:noiseConflict');
        end
        function mixedNames(tc)
            md = mvst_mode(-1,0,1,1);
            md.B0 = 1;
            tc.verifyError(@() mvst_dissyn_sos(md),'mvst:dissyn:modeConflict');
            md.B0 = 0;
            md.A0 = 1;
            tc.verifyError(@() mvst_dissyn_sos(md),'mvst:dissyn:modeConflict');
            tc.verifyError(@() mvst_dissyn_sos(mvst_system(md)),'mvst:dissyn:modeConflict');
        end
        function systemArgument(tc)
            md = mvst_mode(-1,0,1,1);
            md.C = 1;
            md.Bw = 1;
            md.Bwc = 2;
            S = mvst.System.fromstruct(mvst_system(md));
            a = struct('type','l2gain','gamma',1.25);
            tc.rejected(mvst_dissyn_sos(S,a,struct('type','arbitrary'),'feas'));
        end
        function methodDisturbance(tc)
            % The output energy divided by the input energy approaches
            % three for a unit disturbance on a long interval.
            d = struct('type','arbitrary');
            for key = {'Bwc','Dwc'}
                md = mvst_mode(-1,0,1,1);
                md.Bw = 1;
                md.C = 1;
                md.(key{1}) = 2;
                S = mvst.System.fromstruct(mvst_system(md));
                a = struct('type','l2gain','gamma',1.25);
                tc.rejected(mvst_dissyn_sos(S,a,d,'feas'));
                tc.rejected(S.dissyn(a,d,'feas'));
                a.gamma = 3;
                direct = mvst_dissyn_sos(S,a,d,'feas');
                method = S.dissyn(a,d,'feas');
                tc.assertTrue(direct.feas && method.feas);
                tc.verifyEqual(method.gamma,3);
                tc.verifyEqual(method.W(0),direct.W(0),'AbsTol',1e-8);
            end
        end
        function methodConflictingAliases(tc)
            md = mvst_mode(-1,0,1,1);
            md.Bw = 1;
            md.C = 1;
            md.Bwc = 2;
            md.Dwc = 1;
            S = mvst.System.fromstruct(md);
            tc.verifyError(@() S.dissyn(),'mvst:dissyn:noiseConflict');
        end
        function methodControlFeedthrough(tc)
            md = mvst_mode(-1,0,1,1);
            md.Bw = 1;
            md.C = 1;
            md.Du = 1;
            S = mvst.System.fromstruct(md);
            a = struct('type','l2gain','gamma',0.5);
            r = S.dissyn(a,struct('type','arbitrary'),'feas',mvst.Options());
            tc.assertTrue(r.feas);
            tc.verifyLessThan(abs(1+r.K(0)),a.gamma);
        end
        function methodJumpFeedthrough(tc)
            md = mvst_mode(-1,0,1,1,'J',0.25);
            md.Bw = 1;
            md.C = 1;
            md.CJ = 0.1;
            md.Jw = 0.1;
            md.DJw = 3;
            S = mvst.System.fromstruct(mvst_system(md));
            a = struct('type','l2gain','gamma',2);
            d = struct('type','periodic','Tbar',0.5,'deg',0);
            tc.rejected(S.dissyn(a,d,'feas'));
            md.DJw = 0;
            S = mvst.System.fromstruct(mvst_system(md));
            r = S.dissyn(a,d,'feas');
            tc.assertTrue(r.feas);
            tc.verifyNotEmpty(r.KJ);
            % A constant storage would need P > 1/2 on flows and
            % 16P < 4 at the jump, even with zero jump feedthrough.
            md.Jw = 4;
            S = mvst.System.fromstruct(mvst_system(md));
            tc.rejected(S.dissyn(a,d,'feas'));
        end
        function importedDiffusion(tc)
            d = struct('type','arbitrary');
            for key = {'Bwc','Dwc'}
                p = struct('A0',-1,'B0',0,'Bw',1,'C',1);
                p.(key{1}) = 2;
                S = mvst.System.fromstruct(p);
                a = struct('type','l2gain','gamma',1.25);
                tc.rejected(mvst_dissyn_sos(p,a,d,'feas'));
                tc.rejected(S.dissyn(a,d,'feas'));
                a.gamma = 3;
                direct = mvst_dissyn_sos(p,a,d,'feas');
                method = S.dissyn(a,d,'feas');
                tc.assertTrue(direct.feas && method.feas);
                tc.verifyEqual(method.W(0),direct.W(0),'AbsTol',1e-8);
            end
        end
        function importedAliases(tc)
            p = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Bwc',2,'Dwc',1);
            S = mvst.System.fromstruct(p);
            tc.verifyError(@() S.dissyn(),'mvst:dissyn:noiseConflict');
            p.Dwc = {2};
            S = mvst.System.fromstruct(p);
            a = struct('type','l2gain','gamma',3);
            r = S.dissyn(a,struct('type','arbitrary'),'feas');
            tc.verifyTrue(r.feas);
        end
        function importedFlowControl(tc)
            p = struct('A0',-1,'B0',0,'Bw',1,'C',1,'Du',1);
            S = mvst.System.fromstruct(p);
            a = struct('type','l2gain','gamma',0.5);
            r = S.dissyn(a,struct('type','arbitrary'),'feas');
            tc.assertTrue(r.feas);
            tc.verifyLessThan(abs(1+r.K(0)),a.gamma);
        end
        function importedJumpControl(tc)
            % With DJu = 1, KJ = -4 cancels the jump output.
            p = struct('A0',-1,'B0',0,'Bw',1,'C',1,'J',0.25,'CJ',4,'DJu',1);
            a = struct('type','l2gain','gamma',2);
            d = struct('type','periodic','Tbar',0.5,'deg',0);
            S = mvst.System.fromstruct(p);
            r = S.dissyn(a,d,'feas');
            tc.assertTrue(r.feas);
            tc.verifyLessThan((p.CJ+p.DJu*r.KJ)^2,(1-p.J^2)*r.S(0));
        end
        function importedJumpDisturbance(tc)
            p = struct('A0',-1,'B0',0,'Bw',1,'C',1,'J',0.25,'CJ',0.1);
            a = struct('type','l2gain','gamma',2);
            d = struct('type','periodic','Tbar',0.5,'deg',0);
            % Jw = 4 would require 16P < 4, while the flow requires P > 1/2.
            % DJw = 3 alone exceeds the prescribed gain.
            for key = {'Jw','DJw'}
                q = p;
                if strcmp(key{1},'Jw'), q.Jw = 4; else, q.DJw = 3; end
                S = mvst.System.fromstruct(q);
                tc.rejected(mvst_dissyn_sos(q,a,d,'feas'));
                tc.rejected(S.dissyn(a,d,'feas'));
            end
        end
        function multipleModes(tc)
            md = mvst_mode(-1,0,1,1);
            w = mvst_system({md,md});
            tc.verifyError(@() mvst_dissyn_sos(w),'mvst:dissyn:singleMode');
            tc.verifyError(@() mvst_dissyn_sos(mvst_torich(w)),'mvst:dissyn:singleMode');
        end
    end
    methods (Access=private)
        function rejected(tc,r)
            tc.verifyFalse(r.feas);
            tc.verifyTrue(isnan(r.gamma) && isnan(r.gammastar));
            tc.verifyTrue(isempty(r.K) && isempty(r.KJ));
            tc.verifyTrue(isempty(r.S) && isempty(r.W));
            tc.verifyTrue(isempty(r.info.W) && isempty(r.info.Y) && isempty(r.info.YJ));
            tc.verifyFalse(r.info.gate.ok);
            tc.verifyNotEmpty(r.info.gate.reason);
        end
    end
end
