function s = scatter_cylinders(pos,r,ne,ni,lambda,theta,mmax)
%SCATTER_CYLINDERS  2D multiple scattering of a plane wave by parallel cylinders.
%   pos    N x 2 centre coordinates; r cylinder radius; ne, ni outside/inside index
%   lambda vacuum wavelength; theta propagation direction of the wave (rad)
%   mmax   highest angular order kept (default 3)
%   E is parallel to the cylinder axis; time convention exp(-i*w*t).
%   s holds the solution (scattered b, exciting a) and the cross sections per unit
%   length: s.Cext (optical theorem) and s.Csca (far-field integral).
if nargin < 7, mmax = 3; end
k = 2*pi*ne/lambda; ki = 2*pi*ni/lambda; m = (-mmax:mmax).'; M = numel(m); N = size(pos,1);
dJ = @(x) (besselj(m-1,x)-besselj(m+1,x))/2;
dH = @(x) (besselh(m-1,1,x)-besselh(m+1,1,x))/2;
Tm = -(ki*dJ(ki*r).*besselj(m,k*r)-k*dJ(k*r).*besselj(m,ki*r))./ ...
      (ki*dJ(ki*r).*besselh(m,1,k*r)-k*dH(k*r).*besselj(m,ki*r));
kv = k*[cos(theta); sin(theta)];
ainc = 1i.^m.*exp(-1i*m*theta)*exp(1i*(pos*kv)).';
A = eye(N*M); [mm,nn] = ndgrid(m,m);
for j = 1:N
    for l = [1:j-1 j+1:N]
        v = pos(j,:)-pos(l,:); d = hypot(v(1),v(2)); ph = atan2(v(2),v(1));
        H = besselh(nn-mm,1,k*d).*exp(1i*(nn-mm)*ph);       % Graf addition theorem
        A((j-1)*M+(1:M),(l-1)*M+(1:M)) = -Tm.*H;
    end
end
b = reshape(A\reshape(Tm.*ainc,[],1),M,N);
s = struct('pos',pos,'r',r,'k',k,'ki',ki,'m',m,'kv',kv,'b',b,'a',b./Tm);
s.Cext = -4/k*real(sum(sum(b.*conj(ainc))));
ph = (0:719)/720*2*pi; f = 0;
for j = 1:N
    f = f + exp(-1i*k*(pos(j,1)*cos(ph)+pos(j,2)*sin(ph))).*(((-1i).^m.*b(:,j)).'*exp(1i*m*ph));
end
s.phi = ph; s.f = f; s.Csca = 2/(pi*k)*mean(abs(f).^2)*2*pi;
end
