classdef tgainchannels < matlab.unittest.TestCase
    methods (Test)
        function heldCrossWeight(tc)
            S = mvst.System.sampled(0,1,1,1,'Q',1,'R',1,'Bw',1,'S',0.2);
            tc.verifyError(@() S.gamegamma(),'mvst:game_gamma:sd');
        end
        function positiveModes(tc)
            md = mvst_mode(-1,0,1,1);
            md.Bw = 1; md.C = 1; md.Dw = 2;
            S = mvst.System.fromstruct(mvst_system({md,md}));
            r = S.pos('gain',struct('class','switched','norm','L1'));
            tc.verifyEqual(r.gamma,3,'AbsTol',1e-6);
        end
        function disturbanceOnly(tc)
            s = struct('A',-1,'Bw',0,'C',1,'Dwc',1,'Jf',1,'lamf',1);
            r = mvst_l2gain(s);
            tc.verifyEqual(r.gamma,1/sqrt(2),'AbsTol',1e-3);
            tc.verifyEqual(r.info.Thoriz,60);
            % Over [0,T] the kernel for w^2 is (1-exp(-2*(T-t)))/2.
            g = mvst_l2gain_ct_poisson(-1,0,1,0,{}, {1},{1},1,{},0.25);
            tc.verifyEqual(g,sqrt((1-exp(-0.5))/2),'AbsTol',1e-3);
        end
        function unequalChannels(tc)
            % Independent noises. The second moment has drift -1.75
            % and the disturbance adds 4*w^2 per unit time.
            s = struct('A',-1,'Bw',0,'C',1,'Ac',0.5,'Dwc',cat(3,0,2),'Jf',1,'lamf',2);
            r = mvst_l2gain(s);
            tc.verifyEqual(r.gamma,2/sqrt(1.75),'RelTol',2e-3);
            g = mvst_l2gain_ct_poisson(-1,0,1,0,{0;0.5},{2},{1},2);
            tc.verifyEqual(g,r.gamma,'AbsTol',1e-9);
        end
        function channelDimensions(tc)
            s = struct('A',-1,'Bw',0,'C',1,'Jf',1,'lamf',1);
            id = 'mvst:l2gain_ct_poisson:dim';
            for name = {'Ac','Dwc','Jf','Bdf','Dw'}
                u = s; u.(name{1}) = [1 0];
                tc.verifyError(@() mvst_l2gain(u),id);
            end
            s.Dwc = ones(1,1,1,2);
            tc.verifyError(@() mvst_l2gain(s),id);
            tc.verifyError(@() mvst_l2gain_ct_poisson(-1,0,1,0,{}, {},{1},[]), ...
                'mvst:l2gain_ct_poisson:jumps');
        end
        function discreteStorage(tc)
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
            s = struct('A',0,'Bw',1,'C',1,'Dw',1);
            for method = {'auto','sos'}
                r = mvst_passivity(s,struct('class','dt','method',method{1}));
                tc.assertNotEmpty(r.certificate);
                S = r.certificate.S; nu = r.certificate.nu;
                tc.verifyEqual(S,1,'AbsTol',1e-4);
                tc.verifyLessThanOrEqual(max(eig([-S -1;-1 S-2+nu])),1e-6);
                tc.verifyLessThanOrEqual(3*S,4-4*nu+1e-6);
            end
        end
        function discreteMatrixStorage(tc)
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
            A = [0.5 0.2;-0.1 0.3]; B = [1;0.5]; C = [0.4 0.2]; D = 1.5;
            s = struct('A',A,'Bw',B,'C',C,'Dw',D);
            r = mvst_passivity(s,struct('class','dt','method','sos'));
            tc.assertNotEmpty(r.certificate);
            S = r.certificate.S; nu = r.certificate.nu;
            L = [A B]'*S*[A B] - [S C'; C D+D'-nu];
            tc.verifyGreaterThanOrEqual(min(eig(S)),-1e-7);
            tc.verifyLessThanOrEqual(max(eig((L+L')/2)),1e-6);
        end
    end
end
