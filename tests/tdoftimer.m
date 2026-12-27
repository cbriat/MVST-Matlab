classdef tdoftimer < matlab.unittest.TestCase
    properties (Constant)
        sys=struct('a0',1,'a1',0.4,'sig',0.5,'mu',0.5,'B0',1,'Cy',1,...
                   'J0',0.5,'BJ',1,'CJ',1)
    end
    methods (Test)
        function range(tc)
            r=mvst_dof_sos(tc.sys,struct('type','range','Tmin',0.5,'Tmax',1.5));
            tc.assertTrue(r.feas);
            k=r.K; y=r.Yf(0); N=1-y*r.Xf(0);
            tc.verifyEmpty(k.CcJ); tc.verifyEmpty(k.AcJ);
            for t=[0.5 0.9 1.5]
                x=r.Xf(t); c=k.CcJfun(t); a=k.AcJfun(t);
                tc.verifyEqual(c+k.DcJ*x,double(r.ctrl.ChatJ),'AbsTol',1e-9);
                h=N*(a+k.BcJ*x)+y*(c+(0.5+k.DcJ)*x);
                tc.verifyEqual(h,double(r.ctrl.AhatJ),'AbsTol',1e-9);
            end
            tc.verifyError(@() k.AcJfun(1.6),'mvst:dof:timer');
        end
        function minimum(tc)
            r=mvst_dof_sos(tc.sys,struct('type','minimum','T',1));
            tc.assertTrue(r.feas);
            k=r.K; x=r.Xf(1); y=r.Yf(1); N=1-y*x;
            tc.verifyEqual(k.Ac(2),k.Ac(1),'AbsTol',1e-10);
            tc.verifyEqual(k.Cc(2),k.Cc(1),'AbsTol',1e-10);
            h=N*(k.Ac(2)+k.Bc(2)*x)+y*(k.Cc(2)+(1.4+k.Dc)*x);
            tc.verifyEqual(h,double(subs(r.ctrl.Ahat,r.sym.tau,1)),'AbsTol',1e-9);
            tc.verifyNotEmpty(k.CcJ); tc.verifyNotEmpty(k.AcJ);
        end
    end
end
