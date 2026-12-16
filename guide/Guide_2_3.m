% Example 2.3 · Periodic triangle function
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 66–69
% We retain the heat equation, the boundary control and the point observation of Example 2.2. We now wish to track a continuous periodic triangle function. The reference signal has a Fourier expansion with infinitely many nonzero coefficients.
% In order to use a finite-dimensional exosystem, we retain a finite number of terms in this expansion. This gives two distinct comparisons of interest. We can compare the measured temperature with the truncated series and we can compare it with the original triangle function.
% Standalone script. Set use_book_example=false to run the alternative below.
% Heat: z_t = nu*z_xx + a*z + forcing. Wave: replace z_t by z_tt+2*gamma*z_t.
% BC rows [alpha beta] specify alpha*z + beta*outward derivative = 0
% before adding endpoint loads. An endpoint load F sets nu*normal derivative
% + nu*(alpha/beta)*z = F. Use [1 0] fixed, [0 1] free, [k 1] Robin.
% Locations are rows [center, half-width] in physical units. Zero width
% means a unit point load or point reading. Positive width gives unit area.
% Each R row is [output number, angular frequency, sine, cosine].
% D rows are [frequency, sine, cosine]. r0 (column), d0 are offsets.
clearvars
format short e
use_book_example=true;
N=192; tf=8; t0_plot=0; tail_start=tf/2;
nu=1; a=0; gamma=0.5; wave=false;
if use_book_example
L=1; BC=[1 1;0 1]; input_sign=1; dist_sign=1;
act=[L 0]; dist=[0 0]; obs=[0.25 0]; phi=@(x) cos(pi*x/L);
terms=5; freq=(2*(1:terms)'-1)*pi;
r0=0.5; R=[ones(terms,1) freq zeros(terms,1) -4./freq.^2];
d0=0; D=[];
else
L=1.25; nu=1.5; BC=[1 1;0 1]; input_sign=1; dist_sign=1;
act=[L 0]; dist=[0 0]; obs=[0.25 0]; phi=@(x) cos(pi*x/L);
terms=8; freq=(2*(1:terms)'-1)*pi;
r0=0.5; R=[ones(terms,1) freq zeros(terms,1) -4./freq.^2];
d0=0; D=[1 0 0.2];
end
assert(N>=8 && mod(N,2)==0 && nu>0 && L>0 && tf>t0_plot && t0_plot>=0)
assert(tail_start>=0 && tail_start<=tf && (~wave || gamma>0))
assert(isequal(size(BC),[2 2]) && all(any(BC~=0,2)))
if isempty(R), R=zeros(0,4); end
if isempty(D), D=zeros(0,3); end
m=size(act,1); assert(size(obs,1)==m && numel(r0)==m && iscolumn(r0))
assert(size(R,2)==4 && size(D,2)==3 && all(ismember(R(:,1),1:m)))
assert(all([R(:,2);D(:,1)]>0) && all(isfinite([R(:);D(:);r0;d0])))
loc=[act;dist;obs]; assert(size(loc,1)==2*m+1 && size(loc,2)==2)
assert(all(loc(:,2)>=0 & loc(:,1)>=loc(:,2) & loc(:,1)+loc(:,2)<=L))
om=unique([0;R(:,2);D(:,1)]);
nt=max(1600,ceil(50*tf*max(om)/(2*pi)));
t=linspace(0,tf,nt+1);
% Imaginary part of exp(i*omega*t) times a complex amplitude.
rh=zeros(m,length(om)); rh(:,1)=1i*r0; dh=zeros(1,length(om)); dh(1)=1i*d0;
for j=1:size(R,1)
    k=find(om==R(j,2)); iout=R(j,1);
    rh(iout,k)=rh(iout,k)+R(j,3)+1i*R(j,4);
end
for j=1:size(D,1)
    k=find(om==D(j,1)); dh(k)=dh(k)+D(j,2)+1i*D(j,3);
end
E=exp(1i*om*t); yr=imag(rh*E); d=imag(dh*E);
for n=[N/2 N]
    x=linspace(0,L,n+1)'; h=L/n;
    T=sparse(1:n,2:n+1,ones(n,1),n+1,n+1);
    J=spdiags([1;2*ones(n-1,1);1],0,n+1,n+1);
    M=h*(2*J+T+T')/6; K=nu*(J-T-T')/h-a*M;
    keep=true(n+1,1);
    for side=1:2
        k=1+(side-1)*n;
        if BC(side,2)==0
            keep(k)=false;
        else
            K(k,k)=K(k,k)+nu*BC(side,1)/BC(side,2);
        end
    end
    % Evaluate each linear hat at a point or integrate exactly on a strip.
    H=zeros(n+1,2*m+1);
    for j=1:size(loc,1)
        p=loc(j,1); w=loc(j,2);
        if w==0
            H(:,j)=max(0,1-abs(x-p)/h);
        else
            lo=max(x(1:n),p-w); hi=min(x(2:end),p+w);
            area=max(0,hi-lo)/(2*w); v=((lo+hi)/2-x(1:n))/h;
            H(1:n,j)=area.*(1-v); H(2:end,j)=H(2:end,j)+area.*v;
        end
    end
    if any(sum(abs(H(keep,:)),1)<1e-12)
        error('A load or observation is fixed by a Dirichlet boundary. Move it or change the BC.')
    end
    B=H(keep,1:m)*input_sign; Bd=H(keep,m+1)*dist_sign; C=H(keep,m+2:end).';
    M=M(keep,keep); K=K(keep,keep);
    [V,Lam]=eig(full(K),full(M)); lam=diag(Lam);
    if min(lam)<=1e-10, error('Discrete stability test failed. Check BCs and reaction.'); end
    fprintf('\n%d elements. Minimum eigenvalue of (K,M) = %.6g\n',n,min(lam))
    Z=zeros(sum(keep),length(om)); U=zeros(m,length(om));
    for j=1:length(om)
        s=1i*om(j); if wave, s=s^2+2*gamma*s; end
        W=(K+s*M)\[B Bd]; G=C*W(:,1:m); Gd=C*W(:,end);
        sv=svd(G);
        if sv(end)<1e-12*max(1,sv(1)), error('Transfer unresolved at omega=%g',om(j)); end
        if sv(end)<1e-6*max(1,sv(1)), warning('Small singular value at omega=%g',om(j)); end
        U(:,j)=G\(rh(:,j)-Gd*dh(j));
        Z(:,j)=W*[U(:,j);dh(j)];
        fprintf('omega %8.4g   min singular value %.4e   control [sin cos] by channel\n',om(j),sv(end))
        disp([real(U(:,j)) imag(U(:,j))])
    end
    fprintf('Zero frequency cosine = constant. Max balance residual %.3e\n',max(max(abs(C*Z-rh))))
    u=imag(U*E); z=zeros(n+1,numel(t)); xx=x(keep);
    A0=V\(phi(xx)-imag(sum(Z,2)));
    if wave
        A1=V\(psi(xx)-imag(Z*(1i*om)));
        modes=zeros(length(lam),length(t));
        for k=1:length(lam)
            delta=lam(k)-gamma^2;
            if delta>0
                f=sqrt(delta); P=exp(-gamma*t).*cos(f*t); Q=exp(-gamma*t).*sin(f*t)/f;
            elseif delta<0
                f=sqrt(-delta); slow=exp(-lam(k)*t/(gamma+f));
                P=slow.*(1+exp(-2*f*t))/2; Q=-slow.*expm1(-2*f*t)/(2*f);
            else
                P=exp(-gamma*t); Q=t.*P;
            end
            modes(k,:)=A0(k)*P+(A1(k)+gamma*A0(k))*Q;
        end
    else
        modes=bsxfun(@times,A0,exp(-lam*t));
    end
    z(keep,:)=imag(Z*E)+V*modes;
    y=C*z(keep,:); e=y-yr;
    fprintf('Channel    signed final error     max abs error from t=%g\n',tail_start)
    for k=1:m, fprintf('%4d %22.7e %22.7e\n',k,e(k,end),max(abs(e(k,t>=tail_start)))); end
    if n==N/2, coarse=y; end
end
fprintf('Max sampled change in output on refinement %.5e\n',max(max(abs(y-coarse))))
figure(1); clf
for k=1:m
    subplot(m,1,k); plot(t,y(k,:),'b',t,yr(k,:),'r--','LineWidth',1.4)
    grid on; xlim([t0_plot tf]); ylabel(sprintf('Output %d',k)); legend('Measured','Target')
end
xlabel('Time')
figure(2); clf
subplot(2,1,1); plot(t,e.'); grid on; ylabel('Output - target'); xlim([t0_plot tf])
subplot(2,1,2); plot(t,u.'); grid on; ylabel('Control'); xlabel('Time'); xlim([t0_plot tf])
figure(3); clf
idx=unique([1:4:numel(t) numel(t)]);
surf(x,t(idx),z(:,idx).','EdgeColor','none'); view(40,28)
xlabel('Position'); ylabel('Time'); zlabel('Temperature'); ylim([t0_plot tf]); colorbar

if use_book_example
    triangle=abs(mod(t+1,2)-1);
    figure(4); clf; plot(t,triangle,'k--',t,yr,'b'); legend('Triangle','Fourier target')
    fprintf('Max sampled Fourier truncation error %.6g\n',max(abs(triangle-yr)))
end

%% Tracking movie
% Green dot: computed output. Red ring: reference. Close to stop.
% For averages, blue and gold denote positive and negative contributions.
% Choose the target baseline to see the signed tracking error.
trY=y; trR=yr; trF=z;
trP=cell(1,size(trY,1)); trS=trP; trLabel=trP;
trPos=[]; trMarks={}; trShape=[]; trX=[];
trX=x;
trPos=obs;
for jj=1:size(trPos,1)
    mid=trPos(jj,1); half=trPos(jj,2);
    if half>0
        aa=max(0,mid-half); bb=min(L,mid+half);
        ss=[aa; x(x>aa & x<bb); bb];
        trS{jj}=ss; trP{jj}=interp1(x,z,ss);
        trLabel{jj}=sprintf('\\Omega_c   [%.4g, %.4g]',aa,bb);
    end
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
