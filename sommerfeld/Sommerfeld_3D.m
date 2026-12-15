% Gilliam & Schulenberger, Acta Applicandae Mathematicae 6 (1986), 63-94.
% Pure TM packets, Theorem 3.1 and Sections 6, 11. Run as a script.
% Dimensionless epsilon0 = mu0 = mu1 = 1. No toolbox required.
% Finite Fourier quadrature for a 3-D field. Show the interface at x3=0+.
clearvars; close all; clc
e=3; sigma=1;                    % lower permittivity and conductivity
K=1.5; bx=.32; by=.24;          % carrier and spectral standard deviations
nx=81; ny=25;                    % odd, full spectral grid counts
x=-10:.125:24; y=-12:.25:12;
t=linspace(0,12,121); gain=[1 1]; % surface and AH peak E3 at 0+, t=0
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
end
% Paired +/- ky modes give cos(ky*y). Do not conjugate time factors.
C=cos(y(:)*ky);
s.Z=zeros(numel(y),numel(x),numel(t),2);
for b=1:2
    for it=1:numel(t)
        u=gain(b)*W.*exp(L(:,:,b)*t(it));
        s.Z(:,:,it,b)=C*real(u.'*phase);
    end
end
s.t=t; s.names=names; s.x=x; s.mid=find(y==0,1);
limit=max(abs(gain));
f=figure('Name','Sommerfeld | Fields over the interface','NumberTitle','off',...
 'Color','w','Units','normalized','Position',[.04 .12 .92 .75]);
colormap(f,interp1([-1 -.25 0 .25 1],[.03 .17 .45; .13 .6 .8; .9 .94 .94;1 .62 .22;.72 .12 .04],linspace(-1,1,257)))
for b=1:2
    a=axes('Parent',f,'Position',[.055+.49*(b-1) .20 .405 .68]);
    Z=s.Z(:,:,1,b);
    s.surf(b)=surf(a,x,y,Z,'EdgeColor','none','FaceColor','interp');
    hold(a,'on')
    s.line(b)=plot3(a,x,zeros(size(x)),Z(s.mid,:),'k','LineWidth',1.6);
    axis(a,[min(x) max(x) min(y) max(y) -limit limit])
    caxis(a,[-limit limit]); pbaspect(a,[1.55 1 .85]); view(a,[-22 28]); grid(a,'on')
    xlabel(a,'x_1'); ylabel(a,'x_2'); zlabel(a,'E_3'); s.tt(b)=title(a,' ');
end
uicontrol(f,'Style','text','String','Black curve = earlier profile along x_2 = 0    |    Height = vertical electric field at the upper interface',...
 'BackgroundColor','w','Units','normalized','Position',[.02 .92 .96 .055],'FontSize',13);
s.play=uicontrol(f,'Style','togglebutton','String','Play','Units','normalized',...
 'Position',[.055 .018 .115 .055],'Callback',@runShow);
s.slider=uicontrol(f,'Style','slider','Units','normalized','Position',[.19 .025 .58 .04],...
 'Min',1,'Max',numel(t),'Value',31,'SliderStep',[1 10]/(numel(t)-1),'Callback',@seekTime);
s.clock=uicontrol(f,'Style','text','Units','normalized','Position',[.78 .016 .20 .05],...
 'BackgroundColor','w','FontSize',13);
guidata(f,s); showFrame(s,31)
% Start at t=3 so the difference is visible before pressing Play.
function showFrame(s,i)
set(s.slider,'Value',i); set(s.clock,'String',sprintf('Time = %.1f',s.t(i)))
for b=1:2
    Z=s.Z(:,:,i,b);
    set(s.surf(b),'ZData',Z,'CData',Z);
    set(s.line(b),'ZData',Z(s.mid,:));
    set(s.tt(b),'String',sprintf('%s     |     peak = %.4f',s.names{b},max(abs(Z(:)))))
end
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
