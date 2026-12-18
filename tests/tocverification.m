classdef tocverification < matlab.unittest.TestCase
    methods (TestClassSetup)
        function paths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end
    methods (Test)
        function expandingPoisson(tc)
            S = mvst.System.poisson(-1,0,2,1,'Q',1,'R',1,'X0',1);
            r = S.ocfinite(1);
            tc.verifyEqual(r.cost,expm1(1),'RelTol',1e-7);
            tc.verifyError(@() S.ocinfinite(),'mvst:care_ct:converge');
            tc.verifyError(@() mvst_care_ct_poisson(-1,0,{},{},{2},1,1,1),'mvst:care_ct:converge');
        end
        function controlledPoisson(tc)
            % G(P) = 1+P-P^2. The stabilizing root is positive.
            S = mvst.System.poisson(-1,1,2,1,'Q',1,'R',1,'X0',2,'W',3);
            r = S.ocinfinite(); avg = S.ocaverage();
            p = (1+sqrt(5))/2;
            tc.verifyEqual(r.K{1},-p,'AbsTol',1e-8);
            tc.verifyEqual(r.cost,2*p,'AbsTol',1e-8);
            tc.verifyEqual(r.abscissa,1-2*p,'AbsTol',1e-8);
            tc.verifyEqual(avg.rho,3*p,'AbsTol',1e-8);
        end
        function crossWeight(tc)
            % For S=1/2, 1-2P-(P+1/2)^2=0 and K=-(P+1/2).
            S = mvst.System.poisson(-1,1,1,1,'Q',1,'R',1,'S',0.5);
            r = S.ocinfinite(); z = S.stabilize();
            tc.verifyEqual([r.K{1} z.K],repmat(1-sqrt(3),1,2),'AbsTol',1e-8);
            tc.verifyTrue(z.check.stable);
        end
        function multipleResets(tc)
            % The Brownian term adds 1/4 and the two resets add 3/2-1.
            md = mvst_mode(-1,0,1,1,'Ac',0.5,'Jf',cat(3,2,0),'lamf',[0.5 1]);
            [P,K] = mvst_care_ct(md);
            tc.verifyEqual(P,0.8,'AbsTol',1e-8);
            tc.verifyEqual(K,0);
            [t,V,~,ok] = mvst_dre_ct_poisson(-1,0,{0.5},{},{2,0},[0.5 1],1,1,2,3,2);
            tc.verifyTrue(ok);
            tc.verifyEqual(t,[0 2]);
            tc.verifyEqual(V(:),[0.8+2.2*exp(-2.5);3],'AbsTol',1e-7);
        end
        function jumpDimensions(tc)
            md = mvst_mode(-1,0,1,1,'Jf',1,'lamf',[-1 2]);
            tc.verifyError(@() mvst_ric_ct(1,md),'mvst:ric_ct:jumps');
            md = mvst_mode(-1,1,1,1,'Jf',1,'lamf',1,'BJf',1);
            tc.verifyError(@() mvst_ric_ct(1,md),'mvst:ric_ct:jumpControl');
        end
        function largeCost(tc)
            md = mvst_mode(1,0,1,1);
            for count = 1:2
                r = mvst_solve_finite(mvst_system(repmat({md},1,count)),12);
                tc.verifyEqual(r.t(1),0);
                tc.verifyEqual(r.cost,expm1(24)/2,'RelTol',1e-7);
            end
        end
        function incomplete(tc)
            % The finite mathematical value exceeds the numerical limit.
            md = mvst_mode(1,0,1,1);
            tc.verifyError(@() mvst_solve_finite(mvst_system(md),120),'mvst:dre_ct:incomplete');
            tc.verifyError(@() mvst_solve_finite(mvst_system({md,md}),120),'mvst:solve_finite:incomplete');
            [~,P,K,ok] = mvst_dre_ct_poisson(1,0,{},{},{1},1,1,1,120,0,2);
            tc.verifyFalse(ok); tc.verifyEmpty(P); tc.verifyEmpty(K);
        end
        function inputBlock(tc)
            md = mvst_mode(-1,1,0,-1);
            tc.verifyError(@() mvst_solve_finite(mvst_system(md),1),'mvst:ric_ct:pivot');
            tc.verifyError(@() mvst_dre_ct_poisson(-1,1,{},{},{1},1,0,-1,1,0,2),'mvst:ric_ct:pivot');
            md.Bc = 1; md.Ac = 0; md.Nc = 1;
            tc.verifyError(@() mvst_ric_ct(1,md),'mvst:ric_ct:pivot');
            [~,K,Theta] = mvst_ric_ct(2,md);
            tc.verifyEqual([K Theta],[-2 1]);
        end
        function stabilizingBranch(tc)
            [P,K] = mvst_care_ct(mvst_mode(1,1,0,1));
            tc.verifyEqual([P K],[2 -2],'AbsTol',1e-8);
            [P,K] = mvst_care_ct_poisson(1,1,{},{},{1},1,0,1);
            tc.verifyEqual([P K],[2 -2],'AbsTol',1e-8);
        end
        function manualStabilization(tc)
            % Check the printed margins with the full second-moment matrix.
            A=[0 1;1 0.5]; B=[0;1];
            margins=[-1.8162 -1.5483 -0.7905 -0.0985];
            levels=[0 0.3 0.6 0.9];
            for j=1:numel(levels)
                C=levels(j)*[0 0;1 0]; D=levels(j)*B;
                S=mvst.System.ct(A,B,'Q',eye(2),'R',1,'Ac',C,'Bc',D);
                r=S.stabilize();
                F=A+B*r.K; G=C+D*r.K;
                L=kron(eye(2),F)+kron(F,eye(2))+kron(G,G);
                alpha=max(real(eig(L)));
                tc.verifyTrue(r.check.stable);
                tc.verifyEqual(r.check.margin,alpha,'AbsTol',1e-9);
                tc.verifyEqual(alpha,margins(j),'AbsTol',5e-5);
            end
        end
        function manualNoiseLimit(tc)
            % The analytical obstruction also holds at equality.
            for sigma=[1 1.2 1.5 1.8]
                S=mvst.System.ct([0 1;1 0.5],[0;1],'Q',eye(2),'R',1, ...
                    'Ac',sigma*[0 0;1 0],'Bc',sigma*[0;1]);
                tc.verifyError(@() S.stabilize(struct('Tmax',10)), ...
                    'mvst:care_ct:converge');
            end
        end
        function coupled(tc)
            % Compare against the exact linear flow for two uncontrolled modes.
            m1 = mvst_mode(-1,0,1,1,'Jf',2,'lamf',0.5);
            m2 = mvst_mode(-2,0,3,1);
            Pi = [-2 2; 1 -1]; L = diag([-0.5 -4])+Pi;
            sys = mvst_system({m1,m2},'Pi',Pi,'pi0',[0.4 0.6]);
            r = mvst_solve_infinite(sys);
            P = -(L\[1;3]);
            tc.verifyEqual([r.P{:}],P.','AbsTol',1e-8);
            tc.verifyEqual(r.abscissa,max(eig(L)),'AbsTol',1e-10);
            f = mvst_solve_finite(sys,2);
            tc.verifyEqual(f.cost,sys.pi0*(eye(2)-expm(2*L))*P,'AbsTol',1e-7);
            tc.verifyError(@() mvst_solve_infinite(sys,struct('maxit',1)), ...
                'mvst:solve_infinite:converge');
        end
        function unstableCoupling(tc)
            % Both diagonal blocks decay after including the exit rates,
            % whereas the full second-moment generator has eigenvalue 0.5.
            md = mvst_mode(0.25,0,0,1);
            sys = mvst_system({md,md},'Pi',[-1 1;1 -1]);
            tc.verifyError(@() mvst_solve_infinite(sys),'mvst:solve_infinite:converge');
        end
    end
end
