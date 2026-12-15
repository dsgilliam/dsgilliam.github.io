% Gilliam & Schulenberger, Acta Applicandae Mathematicae 6 (1986), 63-94.
% Pure TM packets, Theorem 3.1 and Sections 6, 11. Run as a script.
% Dimensionless epsilon0 = mu0 = mu1 = 1. No toolbox required.
% Finite Fourier quadrature for a 3-D field. Vertical cut at x2=0.
clearvars; close all; clc
e=3; sigma=1;                    % lower permittivity and conductivity
K=1.5; bx=.32; by=.24;          % carrier and spectral standard deviations
nx=81; ny=25;                    % odd, full spectral grid counts
x=linspace(-8,8,241); z=linspace(0,2,41);
t=0:.1:8;
assert(e>1 && sigma>0 && K>4*bx && min([bx by])>0 && mod(ny,2)==1 && mod(nx,2)==1)
kx=linspace(K-4*bx,K+4*bx,nx); ky=linspace(0,4*by,(ny+1)/2);
% +/- ky combine as a cosine. Trapezoidal endpoint weights.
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
for b=2:2 % AH only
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
end
% Parseval in the two horizontal variables, exact exponential integrals
% in depth. Common Fourier constants cancel on dividing by initial energy.
% W includes trapezoid weights once. Multiply by Gaussian again, not W.
G0=exp(-.5*(((X-K)/bx).^2+(Y/by).^2));
r=l./a;
U=(1+(q.^2+l.^2)./k2)./(4*q);
V=(e*r.^2.*(1+p.^2./k2)+l.^2./k2)./(4*p);
F=-q.*l./k2; % positive downward
D=sigma*r.^2.*(1+p.^2./k2)./(2*p);
res=[2*l.*U+F,2*l.*V-F+D];
fprintf('Max modal half-space energy residual %.3e\n',max(abs(res(:))))
assert(max(abs(res(:)))<1e-8)
norm0=sum(sum(W.*G0.*(U+V)));
s.t=t; s.x=x; s.z=[-fliplr(z) z]; s.budget=zeros(numel(t),4);
% x2=0 symmetry leaves E1,E3,H2. Take real fields BEFORE products.
for j=1:2
    if j==1, d=p; f0=r; ep=e; zz=-fliplr(z);
    else, d=-q; f0=ones(size(q)); ep=1; zz=z; end
    base=exp(zz(:)*d(:).');
    coeff={1i*d.*X.*f0./k2,f0,-1i*X.*l./k2};
    rows=(j-1)*numel(z)+(1:numel(z));
    for it=1:numel(t)
        w=W.*exp(l*t(it));
        for m=1:3
            tmp=w.*coeff{m};
            Z=sum(reshape(base.*tmp(:).',numel(z),nx,[]),3);
            v{m}=real(Z*phase);
        end
        s.energy(rows,:,it)=.5*(ep*(v{1}.^2+v{2}.^2)+v{3}.^2);
        s.sx(rows,:,it)=-v{2}.*v{3}; s.sz(rows,:,it)=v{1}.*v{3};
        if j==1
            weight=W.*G0.*exp(2*l*t(it));
            s.budget(it,:)=weight(:).'*[U(:) V(:) F(:) D(:)]/norm0;
        end
    end
end
nz=numel(z);
fprintf('Normal flux mismatch %.3e\n',max(abs(reshape(s.sz(nz,:,:)-s.sz(nz+1,:,:),[],1))))
disp(' time       upper       lower       downward rate     Joule rate')
disp([t(1:10:end).' s.budget(1:10:end,:)])
f=figure('Name','AH wave | Energy and transport','Color','w','Units','normalized','Position',[.08 .09 .84 .8]);
a=axes('Parent',f,'Position',[.08 .56 .81 .36]); hold(a,'on')
for j=1:2
    rows=(j-1)*nz+(1:nz);
    s.im(j)=imagesc(a,x,s.z(rows),zeros(nz,numel(x)));
end
s.maxE=max(s.energy(:)); s.maxS=max(hypot(s.sx(:),s.sz(:)));
colormap(a,interp1([0 .03 .2 .6 1],[.025 .08 .14;.04 .22 .32;.03 .53 .56;.92 .56 .16;1 .96 .64],linspace(0,1,256)));
caxis(a,[0 s.maxE]); colorbar(a); axis(a,'equal'); axis(a,[-8 8 -2 2]); set(a,'YDir','normal')
plot(a,x,zeros(size(x)),'w:'); xlabel(a,'x_1'); ylabel(a,'x_3')
s.ix=1:6:numel(x); s.iz=[4:6:40 43:6:79];
[xx,zz]=meshgrid(x(s.ix),s.z(s.iz));
s.ar=quiver(a,xx,zz,zeros(size(xx)),zeros(size(xx)),0,'w','LineWidth',1.2,'MaxHeadSize',1);
s.tt=title(a,' ');
a=axes('Parent',f,'Position',[.08 .17 .40 .26]); hold(a,'on')
plot(a,t,[s.budget(:,1:2),1-sum(s.budget(:,1:2),2)],'LineWidth',2);
legend(a,{'Above','Below','Converted to heat'},'Location','east'); grid(a,'on')
ylim(a,[0 1]); xlabel(a,'Time'); ylabel(a,'Fraction of initial energy')
s.mark=plot(a,[0 0],[0 1],'k:');
a=axes('Parent',f,'Position',[.57 .17 .37 .26]); hold(a,'on')
plot(a,x,zeros(size(x)),'k:'); s.flux=plot(a,x,-s.sz(nz,:,1),'LineWidth',1.6);
ylim(a,[-.01 .17]*max(abs(reshape(s.sz(nz,:,:),[],1)))/.153); grid(a,'on')
xlabel(a,'x_1'); ylabel(a,'Downward flux at interface')
s.nz=nz;
s.play=uicontrol(f,'Style','togglebutton','String','Play','Units','normalized',...
 'Position',[.055 .018 .115 .055],'Callback',@runShow);
s.slider=uicontrol(f,'Style','slider','Units','normalized','Position',[.19 .025 .58 .04],...
 'Min',1,'Max',numel(t),'Value',1,'SliderStep',[1 10]/(numel(t)-1),'Callback',@seekTime);
s.clock=uicontrol(f,'Style','text','Units','normalized','Position',[.78 .016 .20 .05],...
 'BackgroundColor','w','FontSize',13);
guidata(f,s); showFrame(s,1)
function showFrame(s,i)
set(s.slider,'Value',i); set(s.clock,'String',sprintf('Time = %.1f',s.t(i)))
for j=1:2
    rows=(j-1)*s.nz+(1:s.nz);
    set(s.im(j),'CData',s.energy(rows,:,i))
end
u=s.sx(s.iz,s.ix,i); v=s.sz(s.iz,s.ix,i);
mag=hypot(u,v); scale=.32./sqrt(s.maxS*max(mag,eps));
set(s.ar,'UData',u.*scale,'VData',v.*scale)
set(s.mark,'XData',[1 1]*s.t(i)); set(s.flux,'YData',-s.sz(s.nz,:,i))
set(s.tt,'String',sprintf('Energy density and flux (arrow length proportional to sqrt of magnitude)   |   %.2f%% remaining',100*sum(s.budget(i,1:2))))
end
function seekTime(src,~)
s=guidata(src); set(s.play,'Value',0,'String','Play')
showFrame(s,round(src.Value))
end
function runShow(src,~)
s=guidata(src);
if ~src.Value, src.String='Play'; return; end
src.String='Pause'; i=round(s.slider.Value);
if i==numel(s.t), i=0; end
while isgraphics(src) && src.Value && i<numel(s.t)
    i=i+1; showFrame(s,i); drawnow; pause(.09)
end
if isgraphics(src), set(src,'Value',0,'String','Play'); end
end
