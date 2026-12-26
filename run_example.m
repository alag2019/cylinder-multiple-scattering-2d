% Square array of 100 dielectric rods with one missing row (a line defect).
clear; close all;
a = 4; r = 0.8; ni = sqrt(11.4); lambda = 10.52;
[ix,iy] = meshgrid(1:10,[1:5 7:11]); pos = a*[ix(:) iy(:)];
s = scatter_cylinders(pos,r,1,ni,lambda,0,3);      % wave travels along +x
[X,Y] = meshgrid(-8:0.25:52,-4:0.25:52); E = field_map(s,X,Y);
fprintf('Cext = %.4f, Csca = %.4f (equal for lossless rods)\n',s.Cext,s.Csca);
figure('Color','w'); imagesc(X(1,:),Y(:,1),abs(E).^2); axis xy image; colorbar; hold on;
t = linspace(0,2*pi,40);
for j = 1:size(pos,1), plot(pos(j,1)+r*cos(t),pos(j,2)+r*sin(t),'w'); end
xlabel('x'); ylabel('y'); title('|E|^2, light guided along the missing row'); saveas(gcf,'example.png');
