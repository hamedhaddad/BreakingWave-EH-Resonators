function tf = has_gatoolbox()
%HAS_GATOOLBOX  True when the Global Optimization Toolbox (ga, gamultiobj)
%is installed and licensed.
tf = exist('ga', 'file') == 2 && exist('gamultiobj', 'file') == 2 && ...
     license('test', 'GADS_Toolbox');
end
