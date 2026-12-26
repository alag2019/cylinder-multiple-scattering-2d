function E = field_map(s,X,Y)
%FIELD_MAP  Total electric field (unit incident amplitude) at the points X, Y.
E = exp(1i*(s.kv(1)*X+s.kv(2)*Y)); inside = zeros(size(X)); mmax = max(s.m);
for j = 1:size(s.pos,1)
    inside(hypot(X-s.pos(j,1),Y-s.pos(j,2)) < s.r) = j;
end
o = inside == 0;
for j = 1:size(s.pos,1)
    dx = X-s.pos(j,1); dy = Y-s.pos(j,2); d = hypot(dx,dy); ph = atan2(dy,dx); in = inside == j;
    % outside: Hankel functions by (stable) upward recurrence, H(-m) = (-1)^m H(m)
    z = s.k*d(o); u = exp(1i*ph(o)); Hp = besselh(0,1,z); Hc = besselh(1,1,z);
    F = s.b(mmax+1,j)*Hp;
    for m = 1:mmax
        F = F + Hc.*(s.b(mmax+1+m,j)*u.^m + (-1)^m*s.b(mmax+1-m,j)*u.^(-m));
        Hn = 2*m./z.*Hc-Hp; Hp = Hc; Hc = Hn;
    end
    E(o) = E(o) + F;
    E(in) = 0;
    for q = 1:numel(s.m)
        m = s.m(q);
        c = (s.a(q,j)*besselj(m,s.k*s.r)+s.b(q,j)*besselh(m,1,s.k*s.r))/besselj(m,s.ki*s.r);
        E(in) = E(in) + c*besselj(m,s.ki*d(in)).*exp(1i*m*ph(in));
    end
end
end
