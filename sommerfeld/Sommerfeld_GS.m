% Gilliam & Schulenberger, Acta Applicandae Mathematicae 6 (1986), 63-94.
% Pure TM packets, Theorem 3.1 and Sections 6, 11. Run as a script.
% Dimensionless epsilon0 = mu0 = mu1 = 1. No toolbox required.
% Finite Fourier quadrature for a 3-D field. Show the x2=0 cross section.
% Each panel is signed E3. Keep the one-sided traces distinct at x3=0.
clearvars; close all; clc
e=3; sigma=1;                    % lower permittivity and conductivity
K=1.5; bx=.32; by=.24;          % carrier and spectral standard deviations
nx=81; ny=25;                    % odd, full spectral grid counts
x=linspace(-13,33,321); z=linspace(0,6,61);
t=linspace(0,18,181); gain=[1 1]; % surface and AH peak E3 at 0+, t=0
writeMovie=false;                % true saves MP4 in current folder
assert(e>1 && sigma>0 && K>4*bx && min([bx by])>0 && mod(ny,2)==1 && mod(nx,2)==1)
kx=linspace(K-4*bx,K+4*bx,nx); ky=linspace(0,4*by,(ny+1)/2);
% +/- ky contribute equally to E3 on x2=0. Trapezoidal endpoint weights.
[X,Y]=ndgrid(kx,ky); W=exp(-.5*(((X-K)/bx).^2+(Y/by).^2));
W([1 end],:)=W([1 end],:)/2; W(:,2:end-1)=2*W(:,2:end-1);
W=W/sum(W(:)); k2=X.^2+Y.^2;
% lambda=-i*s. Squaring the TM matching condition and cancelling
% the trivial factor gives e*lambda^3+sigma*lambda^2+
% (1+e)*k^2*lambda+sigma*k^2=0. Test unsquared equation below.
L=zeros(nx,length(ky),2);
for n=1:numel(X)
    r=roots([e sigma (1+e)*k2(n) sigma*k2(n)]);
    [~,j]=min(imag(r)); [~,h]=min(abs(imag(r)));
    L(n)=r(j); L(n+numel(X))=r(h);
end
% E3(0+)=1 for each mode. E3(0-)=lambda/(e*lambda+sigma).
% exp(i*(kx*x1+ky*x2)+d*x3+lambda*t), d=-q0 above, +q1 below.
% E_parallel=i*d*k_parallel*E3/k^2 from div E=0.
% H_parallel=i*(ky,-kx)*(epsilon*lambda+conductivity)*E3/k^2.
% Verify both curls, both divergences and all tangential jumps.
names={'Surface wave','AH wave','Sum'}; phase=exp(1i*kx(:)*x);
for b=1:2
    l=L(:,:,b); a=e*l+sigma; q=sqrt(k2+l.^2); p=sqrt(k2+l.*a);
    assert(all(real(l(:))<0) && min(real([q(:);p(:)]))>0)
    D=a.*q+l.*p; rel=abs(D)./(abs(a.*q)+abs(l.*p));
    residual=0;
    for j=1:2
        if j==1, d=-q; A=l; F=ones(size(l)); else, d=p; A=a; F=l./a; end
        E=cat(3,1i*d.*X.*F./k2,1i*d.*Y.*F./k2,F);
        H=cat(3,1i*Y.*A.*F./k2,-1i*X.*A.*F./k2,zeros(size(F)));
        G=cat(3,1i*X,1i*Y,d);
        R=cat(3,cross(G,E,3)+l.*H,cross(G,H,3)-A.*E,sum(G.*E,3),sum(G.*H,3));
        residual=max(residual,max(abs(R(:))));
        T=cat(3,E(:,:,1:2),H(:,:,1:2));
        if j==1, T0=T; else, jump=max(abs(T(:)-T0(:))); end
    end
    fprintf('%s: carrier lambda = %.8f %+.8fi\n',names{b},real(l((nx+1)/2,1)),imag(l((nx+1)/2,1)))
    fprintf('TM relative %.3e   Maxwell absolute %.3e   tangential jump %.3e\n',max(rel(:)),residual,jump)
    assert(max([rel(:);residual;jump])<1e-8,'Check branches or conditioning.')
    % Rows run from -6 to 0- then 0+ to +6. Nonconjugate transpose.
    B{b}=[exp(-flip(z(:))*p(:).').*(l(:)./a(:)).';exp(-z(:)*q(:).')];
end
f=figure('Color',[.04 .09 .13],'Position',[30 60 1200 810]);
vmap=linspace(-1,1,513);
% Fixed square-root color contrast. Colorbar values remain physical E3.
cm=interp1([-1 0 1],[.15 .72 1;.035 .075 .12;1 .55 .20],sign(vmap).*sqrt(abs(vmap)));
colormap(f,cm); lim=sum(abs(gain)); nz=numel(z);
for j=1:3
    ax(j)=subplot(3,1,j); hold on
    for h=1:2
        im(j,h)=imagesc(x,z-(h==1)*z(end),zeros(nz,numel(x)));
    end
    set(gca,'YDir','normal','XColor','w','YColor','w','FontSize',11);
    axis tight; caxis([-lim lim]); plot(x,zeros(size(x)),'w:'); ylabel('x_3')
    title(names{j},'Color','w'); cb=colorbar; cb.Color='w'; cb.Label.String='E_3';
end
xlabel('x_1    (section at x_2 = 0)')
if writeMovie, v=VideoWriter('Sommerfeld_GS.mp4','MPEG-4'); v.FrameRate=15; open(v); end
peak=zeros(numel(t),2);
for it=1:numel(t)
    if ~isgraphics(f), break; end
    for b=1:2
        u=gain(b)*W.*exp(L(:,:,b)*t(it));
        S=sum(reshape(B{b}.*u(:).',2*nz,nx,[]),3);
        field{b}=real(S*phase);
        peak(it,b)=max(abs(field{b}(nz+1,:)));
    end
    field{3}=field{1}+field{2};
    for j=1:3
        for h=1:2, set(im(j,h),'CData',field{j}((h-1)*nz+(1:nz),:)); end
    end
    title(ax(1),sprintf('Surface wave     |     t = %5.2f',t(it)),'Color','w')
    drawnow
    if writeMovie, writeVideo(v,getframe(f)); else, pause(.045); end
end
if writeMovie, close(v); end
figure('Color','w'); semilogy(t(1:it),peak(1:it,:),'LineWidth',2); grid on
legend(names(1:2)); xlabel('Dimensionless time'); ylabel('Peak |E_3| on displayed line at 0^+')
