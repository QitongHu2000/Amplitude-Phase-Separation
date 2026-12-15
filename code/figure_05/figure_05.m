function figure_05()
% Build the English and Chinese versions of the same standalone diagram.
% This is optional when reproducing experiments. Both PDFs are supplied.
    folder = fileparts(mfilename('fullpath'));
    scratch = tempname;
    mkdir(scratch);
    previous = pwd;
    restore = onCleanup(@() finish(previous,scratch)); %#ok<NASGU>
    copyfile(fullfile(folder,'overview.tex'),scratch);
    cd(scratch);
    engines = {'pdflatex','xelatex'};
    files = {'figure_05','figure_05_chinese'};
    for j = 1:2
        engine = engines{j};
        texbin = fullfile('/Library/TeX/texbin',engine);
        if ismac && isfile(texbin), engine = texbin; end
        command = sprintf('"%s" -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=%s overview.tex', ...
            engine,files{j});
        [code,logtext] = system(command);
        if code~=0 || ~isfile([files{j},'.pdf'])
            error('APS:diagram','%s could not build the diagram.\n%s',engine,logtext);
        end
    end
    for j = 1:2
        copyfile([files{j},'.pdf'],folder);
    end
end

function finish(previous,scratch)
    cd(previous);
    if isfolder(scratch), rmdir(scratch,'s'); end
end
