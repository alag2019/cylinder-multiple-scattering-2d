% 1) optical theorem: Cext = Csca for lossless rods, single and multiple
rng(1); pos = [0 0; 3 0.5; 1 3.2; -2.5 2];
for P = {pos(1,:),pos}
    s = scatter_cylinders(P{1},0.8,1,3,4,0.4,8);
    assert(abs(s.Cext/s.Csca-1) < 1e-6,'optical theorem %g',s.Cext/s.Csca-1);
end
% 2) lossy rods absorb: Cext > Csca
s = scatter_cylinders(pos,0.8,1,3+0.1i,4,0.4,8); assert(s.Cext > s.Csca,'absorption');
% 3) field and radial derivative continuous across a rod surface
s = scatter_cylinders(pos,0.8,1,3,4,0.4,8); t = linspace(0,2*pi,37); h = 1e-4;
F = @(R) field_map(s,pos(2,1)+R*cos(t),pos(2,2)+R*sin(t));
assert(max(abs(F(0.8+1e-7)-F(0.8-1e-7))) < 1e-4,'continuity');
do = (F(0.8+2*h)-F(0.8+h))/h; di = (F(0.8-h)-F(0.8-2*h))/h;
assert(max(abs(do-di)) < 2e-2*max(abs(do)),'derivative');
% 4) index-matched rods are invisible
s = scatter_cylinders(pos,0.8,1.5,1.5,4,0,4); assert(abs(s.Csca) < 1e-20,'invisible');
disp('PASS cylinder-multiple-scattering-2d');
