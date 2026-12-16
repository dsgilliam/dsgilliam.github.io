% Example 1.2 (Heat Equation)
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 21–24
% We return to the one-dimensional heat equation introduced in Example 1.1. One end of the rod is maintained at zero temperature and the other is insulated. A control supplies heat over the right half of the rod. A constant disturbance acts along the entire rod.
% The measured output is the average temperature over the left half. We wish to choose the control so that this average tracks a prescribed sinusoidal signal while rejecting the constant disturbance. The temperature need not be the same at each point of the observation interval.
% Standalone MATLAB script. Change the switch and run the entire file.
% z_t = nu*z_xx + a*z + b(x)*u + bd(x)*d, y = integral c(x)*z dx.
% Boundary pairs [alpha beta] mean alpha*z + beta*outward_derivative = 0.
% [1 0] Dirichlet, [0 1] Neumann, [k 1] Robin.
% R and D rows are [positive frequency, sine amplitude, cosine amplitude].
% Use [] for no harmonics. Repeated frequencies add. Constants go in r0,d0.
clearvars
format short e
use_book_example = true;
N = 200;                  % fine elements, coarse count N/2
tf = 6; t0_plot = 0;     % display interval
tail_start = 1;          % second mesh comparison starts here
if use_book_example
    L=1; nu=1; a=0;
    BC_left=[1 0]; BC_right=[0 1];
    phi=@(x) 4*cos(pi*x/L);
    b=@(x) (2/L)*(x>=L/2);
    c=@(x) (2/L)*(x<=L/2);
    bd=@(x) ones(size(x));
    r0=0; R=[2 1 0];
    d0=1; D=[];
else
    %% CUSTOM CASE. Edit here. Use elementwise operations on column vectors.
    L=2; nu=1; a=-0.5;
    BC_left=[1 1]; BC_right=[2 1];
    phi=@(x) cos(pi*x/L);
    b=@(x) (2/L)*(x>=L/2);
    c=@(x) (2/L)*(x<=L/2);
    bd=@(x) ones(size(x));
    r0=2; R=[2 1 0; 5 0 3];
    d0=1; D=[sqrt(2) 0.2 0];
end
assert(mod(N,4)==0 && N>=8 && L>0 && nu>0 && tf>t0_plot && t0_plot>=0)
assert(tail_start>=0 && tail_start<=tf)
BC=[BC_left; BC_right];
assert(isequal(size(BC),[2 2]) && all(any(BC~=0,2)))
if isempty(R), R=zeros(0,3); end
if isempty(D), D=zeros(0,3); end
assert(size(R,2)==3 && size(D,2)==3 && all([R(:,1);D(:,1)]>0))
assert(isreal([R;D]) && all(isfinite([R(:);D(:);r0;d0;BC(:)])))
omega=unique([0;R(:,1);D(:,1)]);
nt=max(1200,ceil(40*tf*max(omega)/(2*pi)));
t=linspace(0,tf,nt+1);
% Imaginary part convention. A constant q has coefficient i*q at zero.
rh=1i*r0*(omega==0); dh=1i*d0*(omega==0);
for j=1:length(omega)
    ir=R(:,1)==omega(j); id=D(:,1)==omega(j);
    rh(j)=rh(j)+sum(R(ir,2))+1i*sum(R(ir,3));
    dh(j)=dh(j)+sum(D(id,2))+1i*sum(D(id,3));
end
E=exp(1i*omega*t);
yr=imag(rh.'*E); disturbance=imag(dh.'*E);
if use_book_example
    q=sqrt(2i);
    G=sinh(q/2)*(cosh(q/2)-1)/(q*cosh(q)*(q/2)^2);
    fprintf('Book gains, analytical [sin, cos, constant]  %.8f  %.8f  %.8f\n',real(1/G),imag(1/G),-5/6)
end
for n=[N/2 N]
    %% Continuous piecewise linear elements. Assemble before removing endpoints.
    x=linspace(0,L,n+1)'; h=L/n;
    T=sparse(1:n,2:n+1,ones(n,1),n+1,n+1);
    J=spdiags([1;2*ones(n-1,1);1],0,n+1,n+1);
    M=h*(2*J+T+T')/6;
    K=nu*(J-T-T')/h-a*M;
    keep=true(n+1,1);
    for side=1:2
        k=1+(side-1)*n;
        if BC(side,2)==0
            keep(k)=false;
        else
            K(k,k)=K(k,k)+nu*BC(side,1)/BC(side,2);
        end
    end
    % Four-point Gauss rule. Align jumps with nodes on both grids when possible.
    gp=[-0.861136311594053 -0.339981043584856 0.339981043584856 0.861136311594053];
    gw=[0.347854845137454 0.652145154862546 0.652145154862546 0.347854845137454];
    F=zeros(n+1,4);
    for j=1:4
        p=(1+gp(j))/2; xx=x(1:n)+p*h; o=ones(n,1);
        vals=[o.*b(xx),o.*bd(xx),o.*c(xx),o.*phi(xx)];
        assert(isequal(size(vals),[n 4]) && isreal(vals) && all(isfinite(vals(:))))
        F(1:n,:)=F(1:n,:)+(1-p)*h*gw(j)/2*vals;
        F(2:end,:)=F(2:end,:)+p*h*gw(j)/2*vals;
    end
    M=M(keep,keep); K=K(keep,keep);
    B=F(keep,1); Bd=F(keep,2); C=F(keep,3)'; z0=M\F(keep,4);
    [V,Lam]=eig(full(K),full(M)); lam=diag(Lam);
    fprintf('\n%d elements | largest discrete generator eigenvalue %.7e\n',n,-min(lam))
    if min(lam)<=1e-10
        error('Discrete decay is absent or too slow to resolve. Check reaction and boundary conditions.')
    end
    %% Frequency-by-frequency regulator. Test the requested signal pair.
    uh=zeros(size(rh)); Z=zeros(length(z0),length(omega));
    fprintf('  frequency      |G|          control sin    control cos     amplitude\n')
    for j=1:length(omega)
        W=(K+1i*omega(j)*M)\[B Bd];
        g=C*W(:,1); gd=C*W(:,2); rhs=rh(j)-gd*dh(j);
        tol=100*eps*max(1,norm(C)*norm(W(:,1)));
        if abs(g)<=tol
            if abs(rhs)>100*eps*max([1 abs(rh(j)) abs(gd*dh(j))])
                error('Transfer too small to resolve the requested signal at omega=%g. Check actuator and sensor.',omega(j))
            end
            warning('Unresolved transfer at omega=%g. No control required to numerical tolerance.',omega(j))
        else
            uh(j)=rhs/g;
            if abs(g)<1e-6 || abs(uh(j))>1e3
                warning('Small transfer or large control at omega=%g. Inspect scaling.',omega(j))
            end
        end
        Z(:,j)=W*[uh(j);dh(j)];
        fprintf('%11.5g %13.5e %14.6e %14.6e %14.6e\n',omega(j),abs(g),real(uh(j)),imag(uh(j)),abs(uh(j)))
    end
    fprintf('At frequency zero the cosine column gives the signed constant.\n')
    fprintf('Maximum harmonic balance residual %.3e\n',max(abs(C*Z-rh.')))
    u=imag(uh.'*E);
    z=zeros(n+1,length(t));
    coeff=V\(z0-imag(sum(Z,2)));
    z(keep,:)=imag(Z*E)+V*bsxfun(@times,coeff,exp(-lam*t));
    y=C*z(keep,:); e=y-yr;
    fprintf('Initial output %.8f | signed error at t=%g is %.7e\n',y(1),tf,e(end))
    if n==N/2, y_coarse=y; end
end
gap=abs(y-y_coarse); [peak,k]=max(gap);
fprintf('\nMaximum sampled output difference between meshes %.6e at t=%g\n',peak,t(k))
fprintf('From t=%g through %g the maximum difference is %.6e\n',tail_start,tf,max(gap(t>=tail_start)))
if use_book_example, fprintf('Exact initial average 8/pi = %.8f\n',8/pi); end
figure(1); clf
plot(t,yr,'k--','LineWidth',1.6); hold on
plot(t,y,'b','LineWidth',1.1); hold off
xlim([t0_plot tf]); grid on; xlabel('Time t'); ylabel('Temperature')
legend('Reference','Measured output'); title('1.1   Reference tracking')
figure(2); clf
plot(t,e,'r','LineWidth',1.4); grid on; xlim([t0_plot tf])
xlabel('Time t'); ylabel('y - y_r'); title('1.2   Tracking error')
figure(3); clf
idx = unique([1:10 11:5:numel(t) numel(t)]);
surf(x,t(idx),z(:,idx).','EdgeColor','none'); view(40,28)
xlabel('Position x'); ylabel('Time t'); zlabel('Temperature z')
ylim([t0_plot tf]); colorbar; title('1.3   Temperature field')

%% Tracking movie
% Green dot: computed output. Red ring: reference. Close to stop.
% For averages, blue and gold denote positive and negative contributions.
% Choose the target baseline to see the signed tracking error.
trY=y; trR=yr; trF=z;
trP=cell(1,size(trY,1)); trS=trP; trLabel=trP;
trPos=[]; trMarks={}; trShape=[]; trX=[];
trX=x;
trPos=[L/4 L/4];
for jj=1:size(trPos,1)
    mid=trPos(jj,1); half=trPos(jj,2);
    if half>0
        aa=max(0,mid-half); bb=min(L,mid+half);
        ss=[aa; x(x>aa & x<bb); bb];
        trS{jj}=ss; trP{jj}=interp1(x,z,ss);
        trLabel{jj}=sprintf('\\Omega_c   [%.4g, %.4g]',aa,bb);
    end
end
% A general user-defined observation need not be an interval mean.
if max(abs(trapz(ss,trP{1},1)/(bb-aa)-trY))>1e-7*(1+max(abs(trY)))
    trPos=[]; trP{1}=[];
end
for jj=1:numel(trP)
    if ~isempty(trP{jj})
        ss=trS{jj}; avgCheck=trapz(ss,trP{jj},1)/(ss(end)-ss(1));
        if max(abs(avgCheck-trY(jj,:)))>1e-7*(1+max(abs(trY(jj,:))))
            warning('Sensor profile does not reproduce output %d. Shading omitted.',jj)
            trP{jj}=[];
        end
    end
end
guidePlayer(t,trF,trY,trR,trX,trShape,trPos,trP,trS,trLabel,trMarks)

% Standalone tracking player. The slider also works after playback ends.
function guidePlayer(t,F,Y,R,x,shape,pos,P,S,labels,marks)
green=[0 .43 .33]; red=[.78 .17 .15]; blue=[.1 .29 .52];
m=size(Y,1); nt=numel(t); hasArea=any(~cellfun(@isempty,P));
fig=figure('Color','w','Name','Output tracking','NumberTitle','off',...
    'Units','normalized','Position',[.06 .1 .88 .79]);
button=uicontrol(fig,'Style','togglebutton','String','Pause','Value',1,...
    'Units','normalized','Position',[.025 .02 .09 .05],'Callback',@play);
slider=uicontrol(fig,'Style','slider','Min',1,'Max',nt,'Value',1,...
    'SliderStep',[1 min(nt-1,ceil(nt/20))]/(nt-1),'Units','normalized',...
    'Position',[.13 .025 .52 .04],'Callback',@seek);
shade=uicontrol(fig,'Style','popupmenu','String',{'Shade about output','Shade about target'},...
    'Units','normalized','Position',[.68 .018 .29 .055],'Callback',@refresh);
if ~hasArea, set(shade,'Visible','off'); end
uicontrol(fig,'Style','text','Units','normalized','Position',[.01 .947 .98 .045],...
    'BackgroundColor','w','FontWeight','bold','FontSize',11,...
    'String','Green dot = output      Red ring = target      Error = output minus target');
ax=axes('Parent',fig,'Position',[.065 .57 .88 .32]); hold(ax,'on');
if isempty(shape)
    state=plot(ax,x,reshape(F(:,1),numel(x),[]),'LineWidth',2);
    if numel(state)==1, set(state,'Color',blue); end
    if numel(state)==3, legend(ax,state,{'Port 1','Port 2','Port 3'}); end
    lim=[min(F(:)) max(F(:))];
    if ~isempty(pos), lim=[lim Y(:)' R(:)']; end
    ylim(ax,limits(lim)); xlim(ax,limits(x)); grid(ax,'on'); xlabel(ax,'Position');
    for k=1:size(pos,1)
        line(ax,pos(k,1)+[0 0],ylim(ax),'LineStyle',':','Color',[.5 .5 .5]);
        [dot(k),ring(k)]=symbols(ax);
        if pos(k,2)>0
            barY(k)=plot(ax,pos(k,1)+[-1 1]*pos(k,2),[0 0],'Color',green,'LineWidth',3);
            barR(k)=plot(ax,pos(k,1)+[-1 1]*pos(k,2),[0 0],'--','Color',red,'LineWidth',2);
        end
    end
else
    W=reshape(F(:,1),shape)';
    state=imagesc(ax,[1 shape(1)],[1 shape(2)],interp2(W,2,'linear'));
    axis(ax,'xy','equal','tight'); caxis(ax,limits([min(F(:)) max(F(:))])); colorbar(ax);
    for k=1:numel(marks)
        xy=marks{k}; plot(ax,xy(:,1),xy(:,2),'w.-','LineWidth',2,'MarkerSize',18);
        text(ax,xy(1,1),xy(1,2),sprintf(' %d',k),'BackgroundColor','w','Color',blue);
    end
end
stamp=title(ax,'');
for k=1:m
    left=(k-1)/m+.06; width=1/m-.09;
    height=.31; if hasArea, height=.135; end
    a=axes('Parent',fig,'Position',[left .135 width-.034 height]); hold(a,'on');
    plot(a,t,Y(k,:),'Color',green,'LineWidth',2);
    plot(a,t,R(k,:),'--','Color',red,'LineWidth',1.6);
    ylim(a,limits([Y(k,:) R(k,:)])); xlim(a,limits(t)); grid(a,'on'); xlabel(a,'Time');
    cursor(k)=plot(a,[0 0],ylim(a),':','Color',[.35 .35 .35]);
    meter=axes('Parent',fig,'Position',[left+width-.023 .135 .025 height]);
    hold(meter,'on'); xlim(meter,[0 1]); ylim(meter,ylim(a)); axis(meter,'off');
    plot(meter,[.5 .5],ylim(a),'Color',[.76 .81 .83],'LineWidth',2);
    [live(k),target(k)]=symbols(meter);
    [out(k),ref(k)]=symbols(a); caption(k)=title(a,'','FontSize',10);
    if ~isempty(P{k})
        b=axes('Parent',fig,'Position',[left .36 width .105]); hold(b,'on');
        title(b,labels{k},'FontSize',10); xlim(b,[S{k}(1) S{k}(end)]);
        above(k)=patch(b,'XData',nan(4,1),'YData',nan(4,1),'FaceColor',[.52 .8 .96],'EdgeColor','none');
        below(k)=patch(b,'XData',nan(4,1),'YData',nan(4,1),'FaceColor',[1 .76 .37],'EdgeColor','none');
        profile(k)=plot(b,S{k},P{k}(:,1),'Color',blue,'LineWidth',1.6);
        level(k)=plot(b,xlim(b),[0 0],'Color',green,'LineWidth',2);
        goal(k)=plot(b,xlim(b),[0 0],'--','Color',red,'LineWidth',1.6);
    end
end
busy=false; play([],[]);
    function play(~,~)
        if ~button.Value, button.String='Play'; return; end
        if busy, return; end
        busy=true; button.String='Pause';
        if slider.Value>=nt, slider.Value=1; end
        while isgraphics(fig) && button.Value
            refresh([],[]); drawnow; pause(.035)
            if ~isgraphics(fig) || ~button.Value, break; end
            if slider.Value>=nt
                button.Value=0; button.String='Replay'; break
            end
            slider.Value=min(nt,slider.Value+max(1,round(nt/320)));
        end
        busy=false;
    end
    function seek(~,~)
        button.Value=0; button.String='Play'; refresh([],[]);
    end
    function refresh(~,~)
        j=round(slider.Value); stamp.String=sprintf('Solution at t = %.5g',t(j));
        if isempty(shape)
            vals=reshape(F(:,j),numel(x),[]);
            for ii=1:numel(state), state(ii).YData=vals(:,ii); end
        else
            state.CData=interp2(reshape(F(:,j),shape)',2,'linear');
        end
        for ii=1:m
            v=Y(ii,j); r=R(ii,j);
            set(live(ii),'XData',.5,'YData',v); set(target(ii),'XData',.5,'YData',r);
            set(cursor(ii),'XData',[t(j) t(j)]);
            set(out(ii),'XData',t(j),'YData',v); set(ref(ii),'XData',t(j),'YData',r);
            caption(ii).String=sprintf('%d   y %.4g   y_r %.4g   e %.2g',ii,v,r,v-r);
            if ~isempty(pos)
                set(dot(ii),'XData',pos(ii,1),'YData',v); set(ring(ii),'XData',pos(ii,1),'YData',r);
                if pos(ii,2)>0
                    barY(ii).YData=[v v]; barR(ii).YData=[r r];
                end
            end
            if ~isempty(P{ii})
                z=P{ii}(:,j); base=v; if shade.Value==2, base=r; end
                profile(ii).YData=z; level(ii).YData=[v v]; goal(ii).YData=[r r];
                ylim(profile(ii).Parent,limits([z;v;r]));
                % Insert crossings before splitting the profile into signed areas.
                xx=S{ii}(:); q=z-base; ix=find(q(1:end-1).*q(2:end)<0);
                crossX=xx(ix)-q(ix).*(xx(ix+1)-xx(ix))./(q(ix+1)-q(ix));
                [xx,ord]=sort([xx;crossX]); q=[q;zeros(size(ix))]; q=q(ord);
                Xp=[xx(1:end-1) xx(1:end-1) xx(2:end) xx(2:end)]';
                zp=zeros(numel(q)-1,1); D=[zp q(1:end-1) q(2:end) zp]';
                set(above(ii),'XData',Xp,'YData',base+max(D,0));
                set(below(ii),'XData',Xp,'YData',base+min(D,0));
            end
        end
    end
end
function lim=limits(v)
v=v(isfinite(v)); lo=min(v(:)); hi=max(v(:)); pad=.09*(hi-lo);
if pad==0, pad=.1*max(1,abs(lo)); end
lim=[lo-pad hi+pad];
end
function [dot,ring]=symbols(ax)
dot=plot(ax,NaN,NaN,'o','MarkerSize',10,'MarkerFaceColor',[0 .43 .33],'MarkerEdgeColor','w');
ring=plot(ax,NaN,NaN,'o','MarkerSize',16,'LineWidth',2,'MarkerEdgeColor',[.78 .17 .15]);
end
