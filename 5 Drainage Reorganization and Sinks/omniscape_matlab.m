function [C,P,N] = omniscape_matlab(R,H,varargin)
%OMNISCAPE_MATLAB  Moving-window circuit-theory habitat connectivity.
%
% [C,P,N] = omniscape_matlab(R,H,'radius',20,'blocksize',1)
%
% INPUTS (spatially aligned TopoToolbox GRIDobj objects)
%   R  Resistance: positive finite values = traversable; Inf = absolute
%      barrier; NaN = outside the modeled domain. Zero is not allowed.
%   H  Nonnegative source/target strength; 0 = no source or target but
%      movement is still allowed where R is finite. NaN is treated as 0.
%      [] uses inverse resistance (1/R) as source strength.
%
% NAME-VALUE OPTIONS
%   radius          Circular search radius in pixels (default 10).
%   blocksize       Odd target aggregation size (default 1). Values >1
%                   approximate targets by one habitat cell per block.
%   neighbors       4 or 8 (default 8); diagonal edges have sqrt(2) length.
%   source_threshold Only H > threshold is a source/target (default 0).
%   verbose         true/false, text progress (default true).
%
% OUTPUTS (GRIDobj, same grid and spatial reference as R)
%   C  Cumulative current (sum of per-window cell currents).
%   P  Potential with all in-domain resistances set to 1, including Inf
%      barriers; NaN cells remain outside the modeled domain.
%   N  C/P; NaN where P=0 or outside the modeled domain.
%      Request only C to skip the additional uniform-resistance solves.
%
% This is an independent teaching implementation of the published
% Omniscape algorithm (Landau et al., 2021, doi:10.21105/joss.02829).
% https://docs.circuitscape.org/Omniscape.jl/latest/algorithm/
% Not an exact port: circular null domain, explicit Inf/NaN semantics,
% approximate block targets, no artifact correction or conditional rules.


if nargin < 2, H = []; end
assert(isa(R,'GRIDobj'),'R must be a GRIDobj.');
if ~isempty(H)
    assert(isa(H,'GRIDobj'),'H must be a GRIDobj or [].');
    validatealignment(R,H);
end
p = inputParser;
p.FunctionName = mfilename;
addParameter(p,'radius',10,@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x));
addParameter(p,'blocksize',1,@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=1&&mod(x,2)==1);
addParameter(p,'neighbors',8,@(x) isnumeric(x)&&isscalar(x)&&ismember(x,[4 8]));
addParameter(p,'source_threshold',0,@(x) isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>=0);
addParameter(p,'verbose',true,@(x) islogical(x)&&isscalar(x));
parse(p,varargin{:});
opt = p.Results;
radius = double(opt.radius);
block = double(opt.blocksize);
if block > 1 && block > radius
    warning('omniscape_matlab:BlockSize','Blocksize exceeds radius; many within-block connections may be missed.');
end

res = double(R.Z);
assert(isreal(res)&&ismatrix(res)&&~isempty(res),'R.Z must be a real 2-D raster.');
assert(~any(res(~isnan(res))<=0),'Resistance must be positive, Inf or NaN.');
domain = ~isnan(res);
passable = isfinite(res);
assert(all(isfinite(1./res(passable)))&&all(1./res(passable)>0), ...
    'Resistance range is too extreme for double precision.');
if isempty(H)
    src = zeros(size(res));
    src(passable) = 1./res(passable);
else
    src = double(H.Z);
    assert(isequal(size(src),size(res))&&isreal(src),'H.Z must match R.Z and be real.');
    src(isnan(src)) = 0;
    src(~passable) = 0;
    assert(all(isfinite(src(:)))&&all(src(:)>=0),'Source strengths on traversable cells must be finite and nonnegative.');
end
src(src<=opt.source_threshold) = 0;
[nr,nc] = size(res);

% Generate target locations and target strengths.
[tr,tc,tw] = makeTargets(src,block);
nt = numel(tw);
if nt==0
    warning('omniscape_matlab:NoTargets','No source cells above the threshold.');
end
Cz = zeros(nr,nc);
wantP = nargout >= 2;
if wantP, Pz = zeros(nr,nc); end
if opt.verbose
    fprintf('Omniscape-style calculation: %d targets, radius %d pixels.\n',nt,radius);
end
progressEvery = max(1,ceil(nt/100));
clockStart = tic;
% Only build the reusable geometry when an interior window can exist.
% The disk is connected for either 4 or 8 neighbors.
plan = [];
if nt>0 && nr>=2*radius+1 && nc>=2*radius+1
    plan = buildPlan(radius,nr,opt.neighbors,wantP);
end

for k = 1:nt
    % 1. Clip rasters to the circular window centered on the target.
    r = tr(k); c = tc(k);
    if ~isempty(plan) && r>radius && r<=nr-radius && ...
            c>radius && c<=nc-radius
        % Interior: index only cells in the disk, in column-major order.
        idx = r+(c-1)*nr + plan.offset;
        h = src(idx);
        if block==1
            h(plan.target) = 0;
        else
            r0 = floor((r-1)/block)*block+1;
            c0 = floor((c-1)/block)*block+1;
            h(plan.dr>=r0-r & plan.dr<r0+block-r & ...
              plan.dc>=c0-c & plan.dc<c0+block-c) = 0;
        end
        if any(h>0)
            w = h./max(h);
            b = (w./sum(w)).*tw(k);
            rv = res(idx);
            if all(isfinite(rv))
                % Complete disk: no graph construction or component check.
                gc = 1./rv;
                g = (0.5*gc(plan.i)+0.5*gc(plan.j))./plan.d;
                localC = solveFull(plan,g,b,[]);
                Cz(idx) = Cz(idx) + localC;
            else
                % Arbitrary holes / barriers: preserve original semantics.
                rw = nan(plan.side);
                bw = zeros(plan.side);
                rw(plan.disk) = rv; bw(plan.disk) = b;
                localC = solveWindow(rw,isfinite(rw),bw,plan.center,opt.neighbors);
                Cz(idx) = Cz(idx) + localC(plan.disk);
            end
            if wantP
                if all(~isnan(rv))
                    % Inf barriers are traversable in the null landscape.
                    localP = solveFull(plan,plan.nullG,b,plan.nullFactor);
                    Pz(idx) = Pz(idx) + localP;
                else
                    % NaNs remain excluded in the reference landscape.
                    localP = solveWindow(ones(plan.side),~isnan(rw), ...
                        bw,plan.center,opt.neighbors);
                    Pz(idx) = Pz(idx) + localP(plan.disk);
                end
            end
        end
    else
        % Boundary windows: use the original clipped-window calculation.
        rr = max(1,r-radius):min(nr,r+radius);
        cc = max(1,c-radius):min(nc,c+radius);
        [xx,yy] = meshgrid(cc-c,rr-r);
        circle = (xx.^2 + yy.^2) <= radius^2;
        rwin = res(rr,cc);
        hwin = src(rr,cc);
        hwin(~circle) = 0;
        t = sub2ind(size(rwin),r-rr(1)+1,c-cc(1)+1);

        % 2. Remove the grounded target as a source. For aggregated targets,
        % exclude the entire target block (within-block flow is not modeled).
        if block==1
            hwin(t) = 0;
        else
            r0 = floor((r-1)/block)*block+1;
            c0 = floor((c-1)/block)*block+1;
            hwin(rr>=r0 & rr<r0+block,cc>=c0 & cc<c0+block) = 0;
        end
        if any(hwin(:)>0)
            % 3. Total requested injection equals target strength. Distribute
            % among eligible sources, proportional to their strengths.
            % Rescale before summing to avoid overflow in the source sum.
            w = hwin ./ max(hwin(:));
            injection = (w ./ sum(w(:))) .* tw(k);

            % 4. Solve the resistance network. Disconnected sources contribute
            % no current; do not redistribute their injection to other sources.
            mask = circle & isfinite(rwin);
            localC = solveWindow(rwin,mask,injection,t,opt.neighbors);
            Cz(rr,cc) = Cz(rr,cc) + localC;

            % 5. Repeat with uniform resistance and identical source currents.
            % NaN stays outside the domain; Inf barriers are removed in the null.
            if wantP
                nullMask = circle & domain(rr,cc);
                localP = solveWindow(ones(size(rwin)),nullMask,injection,t,opt.neighbors);
                Pz(rr,cc) = Pz(rr,cc) + localP;
            end
        end
    end % interior/boundary
    if opt.verbose && (k==1 || mod(k,progressEvery)==0 || k==nt)
        elapsed = toc(clockStart);
        fprintf('  %d / %d targets (%3.0f%%), elapsed %.1f min, ETA %.1f min\n', ...
            k,nt,100*k/nt,elapsed/60,elapsed*(nt-k)/k/60);
    end
end

% 6. Package the results without changing the spatial reference.
Cz(~domain) = NaN;
C = makeOutput(R,Cz,'Cumulative current');
P = []; N = [];
if wantP
    Pz(~domain) = NaN;
    P = makeOutput(R,Pz,'Flow potential');
    if nargout >= 3
        Nz = nan(size(res));
        ok = domain & Pz>0;
        Nz(ok) = Cz(ok)./Pz(ok);
        N = makeOutput(R,Nz,'Normalized current');
    end
end
end

function plan = buildPlan(radius,nr,nbr,wantP)
% All interior windows share the same disk graph and grounded node.
side = 2*radius+1;
[dc,dr] = meshgrid(-radius:radius);
disk = dr.^2+dc.^2 <= radius^2;
plan.side = side; plan.disk = disk;
plan.dr = dr(disk); plan.dc = dc(disk);
plan.offset = plan.dr + nr*plan.dc;
plan.center = sub2ind([side side],radius+1,radius+1);
n = nnz(disk); plan.n = n;
node = zeros(side); node(disk) = 1:n;
plan.target = node(plan.center);
[i,j,d] = makeEdges(node,nbr);
plan.i = i; plan.j = j; plan.d = d;
plan.ends = [i;j];
% Compute a fill-reducing ordering ONCE for this graph. The nonzero
% pattern is independent of resistance, so it remains valid for all
% fully traversable windows.
free = (1:n)'; free(plan.target) = [];
A = sparse([i;j],[j;i],ones(2*numel(i),1),n,n);
Lpattern = spdiags(sum(A,2),0,n,n)-A;
perm = symamd(Lpattern(free,free));
plan.order = free(perm(:));
% Map each ungrounded node to its index in the reordered matrix.
map = zeros(n,1); map(plan.order) = 1:n-1;
a = map(i); z = map(j);
e = (1:numel(i))';
keepA = a>0; keepZ = z>0; keepBoth = keepA & keepZ;
% Assemble the grounded Laplacian directly. Each edge contributes g to
% each free endpoint's diagonal and -g to its two off-diagonal entries.
plan.diagEdge = [e(keepA);e(keepZ)];
plan.offEdge = [e(keepBoth);e(keepBoth)];
di = [a(keepA);z(keepZ)];
plan.li = [di;a(keepBoth);z(keepBoth)];
plan.lj = [di;z(keepBoth);a(keepBoth)];
if wantP
    plan.nullG = (0.5+0.5)./d;
    L = assembleFull(plan,plan.nullG);
    [U,flag] = chol(L);
    if flag~=0
        error('omniscape_matlab:Solver','Uniform disk Laplacian is not positive definite.');
    end
    plan.nullFactor = U;
    plan.nullL = L;
end
end

function L = assembleFull(plan,g)
L = sparse(plan.li,plan.lj,[g(plan.diagEdge);-g(plan.offEdge)], ...
    plan.n-1,plan.n-1);
end

function J = solveFull(plan,g,b,U)
% Grounded connected disk. Reuse the symbolic ordering; when solving
% potential also reuse the numeric Cholesky factor and matrix itself.
rhs = b(plan.order);
if isempty(U)
    assert(all(isfinite(g))&&all(g>0),'Invalid edge conductance.');
    L = assembleFull(plan,g);
    [U,flag] = chol(L);
    if flag~=0
        error('omniscape_matlab:Solver','Circuit Laplacian is not positive definite. Check resistance range.');
    end
else
    L = plan.nullL;
end
v = U\(U'\rhs);
if any(~isfinite(v))
    error('omniscape_matlab:Solver','Nonfinite voltages. Check resistance range.');
end
if norm(L*v-rhs,inf)>1e-7*norm(rhs,inf)
    error('omniscape_matlab:Solver','Circuit residual too large. Check resistance range.');
end
V = zeros(plan.n,1); V(plan.order) = v;
q = g.*(V(plan.i)-V(plan.j));
% Same max(inflow,outflow) definition as the reference implementation.
qp = max(q,0); qm = max(-q,0);
inflow = accumarray(plan.ends,[qm;qp],[plan.n 1],@sum,0);
outflow = accumarray(plan.ends,[qp;qm],[plan.n 1],@sum,0);
J = max(inflow,outflow);
end

function [tr,tc,tw] = makeTargets(src,block)
% Each eligible source cell is a target when blocksize=1.
if block==1
    [tr,tc,tw] = find(src);
    return
end
% Approximation: select the eligible habitat cell closest to each block's
% geometric center, and assign it the sum of source strengths in that block.
[nr,nc] = size(src);
maxTargets = ceil(nr/block)*ceil(nc/block);
tr = zeros(maxTargets,1); tc = tr; tw = tr;
k = 0;
for r0 = 1:block:nr
    rr = r0:min(nr,r0+block-1);
    for c0 = 1:block:nc
        cc = c0:min(nc,c0+block-1);
        s = src(rr,cc);
        [a,b,v] = find(s);
        if isempty(v), continue; end
        d2 = (a-(numel(rr)+1)/2).^2 + (b-(numel(cc)+1)/2).^2;
        [~,ix] = min(d2);
        k = k+1;
        tr(k) = rr(a(ix)); tc(k) = cc(b(ix)); tw(k) = sum(v);
        assert(isfinite(tw(k)),'Aggregated source strength overflowed.');
    end
end
tr = tr(1:k); tc = tc(1:k); tw = tw(1:k);
end

function J = solveWindow(res,mask,injection,target,nbr)
% Solve one grounded, undirected resistor network using Kirchhoff's law.
J = zeros(size(res));
if ~mask(target), return; end
n = nnz(mask);
if n<2, return; end
node = zeros(size(res));
node(mask) = 1:n;
t = node(target);
[i,j,d] = makeEdges(node,nbr);
if isempty(i), return; end

% Edge conductance: arithmetic mean of the cell conductances divided
% by edge length (1 or sqrt(2)). Matches the documented Omniscape
% circuit solver convention; not the inverse of mean cell resistance.
gc = 1./res(mask); gc = gc(:);
g = (0.5*gc(i) + 0.5*gc(j))./d;
assert(all(isfinite(g))&&all(g>0),'Invalid edge conductance.');
A = sparse([i;j],[j;i],[g;g],n,n);

% Only the component containing ground can carry current to this target.
% This also avoids a singular Laplacian for disconnected islands.
labels = conncomp(graph(A)); labels = labels(:);
connected = labels==labels(t);
b = injection(mask); b = b(:);
b(~connected) = 0; b(t) = 0;
if ~any(b>0), return; end

% Weighted graph Laplacian: L * V = b. Ground voltage is fixed at zero.
L = spdiags(sum(A,2),0,n,n) - A;
free = find(connected);
free(free==t) = [];
V = zeros(n,1);
V(free) = L(free,free) \ b(free);
if any(~isfinite(V(free)))
    error('omniscape_matlab:Solver','Nonfinite voltages. Check resistance range.');
end
residual = norm(L(free,free)*V(free)-b(free),inf);
if residual > 1e-7*norm(b(free),inf)
    error('omniscape_matlab:Solver','Circuit residual too large. Check resistance range.');
end

% Ohm's law: signed edge currents, then inflow/outflow per node.
% Taking max(inflow,outflow) counts current through a cell once, and
% correctly includes injected current at sources and absorbed current
% at the grounded target. Sum absolute edge currents / 2 alone would
% undercount source and target cells.
q = g .* (V(i)-V(j));
inflow = accumarray([i;j],[max(-q,0);max(q,0)],[n 1],@sum,0);
outflow = accumarray([i;j],[max(q,0);max(-q,0)],[n 1],@sum,0);
J(mask) = max(inflow,outflow);
end

function [i,j,d] = makeEdges(node,nbr)
% Each undirected edge is listed once; no wraparound at raster borders.
[nr,nc] = size(node);
offsets = [0 1; 1 0];
if nbr==8, offsets = [offsets; 1 1; 1 -1]; end
i = zeros(0,1); j = i; d = i;
for k = 1:size(offsets,1)
    dr = offsets(k,1); dc = offsets(k,2);
    rr = max(1,1-dr):min(nr,nr-dr);
    cc = max(1,1-dc):min(nc,nc-dc);
    a = node(rr,cc); b = node(rr+dr,cc+dc);
    keep = a>0 & b>0;
    a = a(keep); b = b(keep);
    i = [i; a(:)]; %#ok<AGROW>
    j = [j; b(:)]; %#ok<AGROW>
    d = [d; repmat(hypot(dr,dc),numel(a),1)]; %#ok<AGROW>
end
end

function G = makeOutput(template,Z,label)
G = template;
G.Z = Z;
G.name = label;
if isprop(G,'zunit'), G.zunit = ''; end
end
