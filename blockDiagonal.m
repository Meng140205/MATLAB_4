function out=blockDiagonal(varargin)
%% 组合分块对角矩阵
rows=0;cols=0;  % 把多个矩阵依次放在大矩阵的对角块上，其余位置为零。用于组合两臂惯量以及杆的平移、转动惯量。
for i=1:nargin
    rows=rows+size(varargin{i},1);
    cols=cols+size(varargin{i},2);
end
out=zeros(rows,cols);
r=0;c=0;
for i=1:nargin
    value=varargin{i};
    nr=size(value,1);nc=size(value,2);
    out(r+(1:nr),c+(1:nc))=value;
    r=r+nr;c=c+nc;
end
end
