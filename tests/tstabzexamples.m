classdef tstabzexamples < matlab.unittest.TestCase
%TSTABZEXAMPLES  Check the Chapter 5 values missing from the older exports.
    methods (TestClassSetup)
        function setupExamples(tc)
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
            root = fileparts(fileparts(mfilename('fullpath')));
            for folder = {'lib','bookutil','examples'}
                tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,folder{1})));
            end
        end
    end

    methods (Test)
        function continuousDelay(tc)
            tc.checkExport(@ex_stabz_delay, {
                'StabzDelayOpenH',   '2.958'
                'StabzDelayClosedH', '-1.196'});
        end

        function discreteDelay(tc)
            tc.checkExport(@ex_stabz_dtdelay, {
                'StabzDtdOpenTau',   '1.243'
                'StabzDtdClosedTau', '0.742'});
        end

        function sampledMarkov(tc)
            tc.checkExport(@ex_stabz_mjls, {
                'StabzMjlsQuarter', '0.731491'
                'StabzMjlsHalf',    '0.659591'
                'StabzMjlsUnit',    '2.650679'});
        end

        function sampledSwitching(tc)
            tc.checkExport(@ex_stabz_switched, {
                'StabzSwSync',      '0.115701'
                'StabzSwPhaseHalf', '0.813835'
                'StabzSwPhaseLate', '1.016857'});
        end
    end

    methods (Access=private)
        function checkExport(tc,example,expected)
            out = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.addTeardown(@setenv,'MVST_FIGDIR',getenv('MVST_FIGDIR'));
            tc.addTeardown(@rng,rng);
            tc.addTeardown(@restoreGraphics,out.Folder,get(groot,'default'),get(groot,'CurrentFigure'));
            setenv('MVST_FIGDIR',out.Folder);
            set(groot,'defaultFigureVisible','off','defaultFigureTag',out.Folder);
            example();

            file = fullfile(out.Folder,'data',[func2str(example) '.tex']);
            tc.assertTrue(isfile(file),file);
            % Compare the printed decimals exactly, including trailing zeros.
            lines = strtrim(splitlines(fileread(file)));
            for i = 1:size(expected,1)
                key = expected{i,1};
                prefix = ['\def\' key '{'];
                found = lines(startsWith(lines,prefix));
                tc.verifyEqual(found,{[prefix expected{i,2} '}']},key);
            end
        end
    end
end

function restoreGraphics(tag,defaults,previous)
% Remove only figures tagged for this export and undo mvst_latexdefaults.
delete(findall(groot,'Type','figure','Tag',tag));
if isgraphics(previous,'figure')
    set(groot,'CurrentFigure',previous);
end
saved = fieldnames(defaults);
current = fieldnames(get(groot,'default'));
for name = {'defaultFigureVisible','defaultFigureTag','defaultTextInterpreter', ...
        'defaultAxesTickLabelInterpreter','defaultLegendInterpreter', ...
        'defaultColorbarTickLabelInterpreter','defaultAxesColorOrder'}
    field = saved(strcmpi(saved,name{1}));
    if ~isempty(field)
        set(groot,name{1},defaults.(field{1}));
    elseif any(strcmpi(current,name{1}))
        set(groot,name{1},'remove');
    end
end
end
