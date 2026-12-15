% Gilliam & Schulenberger, Acta Applicandae Mathematicae 6 (1986), 63-94.
% Pure TM packets, Theorem 3.1 and Sections 6, 11. Run as a script.
% Dimensionless epsilon0 = mu0 = mu1 = 1. No toolbox required.
% Finite Fourier quadrature for a 3-D field. Show the line x2=0 at x3=0+.
clearvars; close all; clc
e=3; sigma=1;                    % lower permittivity and conductivity
K=1.5; bx=.32; by=.24;          % carrier and spectral standard deviations
nx=81; ny=25;                    % odd, full spectral grid counts
x=-13:.025:33;
t=linspace(0,18,181); gain=[1 1]; % surface and AH peak E3 at 0+, t=0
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
end
% At the upper trace the vertical exponential is exactly one.
for b=1:2
    for it=1:numel(t)
        u=gain(b)*W.*exp(L(:,:,b)*t(it));
        profile(it,:,b)=real(sum(u,2).'*phase);
    end
end
peak=squeeze(max(abs(profile),[],2));
disp('     time       Surface peak       AH peak')
disp([t(1:30:end).' peak(1:30:end,:)])
f=figure('Name','Sommerfeld | Interface profiles','NumberTitle','off',...
    'Color','w','Units','normalized','Position',[.10 .10 .78 .78]);
s.t=t; s.y=profile; s.peak=peak; s.names=names;
colors=[.02 .36 .65;.78 .23 .04];
for b=1:2
    a=axes('Parent',f,'Position',[.085 .72-.285*(b-1) .875 .21]);
    plot(a,x,profile(1,:,b),'--','Color',[.52 .52 .52],'LineWidth',1.5);
    hold(a,'on')
    s.line(b)=plot(a,x,profile(1,:,b),'Color',colors(b,:),'LineWidth',2);
    grid(a,'on'); axis(a,[x(1) x(end) -1.1 1.1]*diag([1 1 max(abs(gain)) max(abs(gain))]));
    ylabel(a,'E_3 at 0^+'); s.tt(b)=title(a,' ');
    legend(a,{'Initial profile','Current profile'},'Location','northeast')
end
xlabel(a,'Distance along the interface, x_1')
a=axes('Parent',f,'Position',[.085 .145 .875 .175]); hold(a,'on')
for b=1:2
    curves(b)=plot(a,t,peak(:,b),'Color',colors(b,:),'LineWidth',2);
    s.dot(b)=plot(a,0,peak(1,b),'o','MarkerFaceColor',colors(b,:),'Color',colors(b,:));
end
grid(a,'on'); xlabel(a,'Time'); ylabel(a,'Peak |E_3|'); xlim(a,[0 t(end)])
legend(a,curves,names(1:2),'Location','northeast')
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
    set(s.line(b),'YData',s.y(i,:,b))
    set(s.tt(b),'String',sprintf('%s     |     peak = %.4f',s.names{b},s.peak(i,b)))
    set(s.dot(b),'XData',s.t(i),'YData',s.peak(i,b))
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
