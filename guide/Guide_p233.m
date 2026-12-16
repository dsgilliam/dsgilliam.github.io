% Example — 2D Chafee-Infante with Time-Dependent Regulation
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 233–237
% We consider a Chafee–Infante reaction diffusion equation on a region of length two and height one. The control enters through a mixed boundary condition along the left side. A disturbance imposes the value of the state on the upper side. The remaining two sides are insulated.
% The observation is the average value along the right side, opposite the control. Both the desired average and the disturbance are polynomials in time. This example allows us to study tracking on a finite interval without assuming periodicity of either signal.
% Scaled signals. The full-amplitude run was unstable in this implementation. Both signals are scaled by 0.1. Three β=0.5 stages start at 0, 5 and 10. A 24 by 12 cell grid approximates the boundary traces. The initial field is zero.
clearvars -except companionCheck;
nx=24; ny=12; dt=0.01; tf=100; t=0:dt:tf; nt=numel(t);
h=1/ny; n=nx*ny;
[X,Yg]=ndgrid(((1:nx)-.5)*h,((1:ny)-.5)*h);
x=X(:); y=Yg(:); left=x<h; right=x>max(x)-h/2;
bot=y<h; top=y>max(y)-h/2;
D=@(n) diff(eye(n))/h; L=@(n) -D(n)'*D(n);
A=kron(eye(ny),L(nx))+kron(L(ny),eye(nx));
grad1=@(n) (diag(ones(n-1,1),1)-diag(ones(n-1,1),-1)+diag([1 zeros(1,n-2) -1]))/(2*h);
Dx=kron(eye(ny),grad1(nx)); Dy=kron(grad1(ny),eye(nx));
k=0.1; edge=top;
A=A-diag((k/(1+k*h/2)*left+2/h*edge)/h);
B=left/(1+k*h/2)/h; C=right'/ny; bd=2/h^2*edge;
z0=zeros(size(A,1),1);
lambda=0.4; f=@(z) lambda*(z-z.^3);
M=eye(size(A))-dt*A; W=M\eye(size(A));
Z=zeros(size(A,1),nt); Z(:,1)=z0;
R=.1*(1-t/10).*(1-t/40).*(1-t/80).*(1-t/100); dist=.1*bd*(t/100).^2;
T=C/(-A); G=T*B; beta=.5; J=(M+dt*(1-beta)/beta*B*C/G)\eye(n);
z=.1*ones(n,1); q=zeros(n,3); U=zeros(1,nt); show=1;
for j=1:15
    v=[A+diag(lambda*(1-3*z.^2)) B; C 0]\[-2*lambda*z.^3; R(1)];
    z=v(1:n);
end
q(:,1)=z; U(1)=v(end);
for a=2:nt
    target=R(a); base=0*z;
    for j=1:3
        if t(a)<5*(j-1), break; end
        rhs=f(base+q(:,j));
        if j==1, rhs=rhs+dist(:,a); else, rhs=rhs-f(base); end
        base=base+q(:,j);
        q(:,j)=J*(q(:,j)+dt*(rhs+B*((target/beta-T*rhs)/G)));
        U(a)=U(a)+((target-(1-beta)*C*q(:,j))/beta-T*rhs)/G;
        target=target-C*q(:,j);
    end
end
for a=2:nt
    z=Z(:,a-1); Z(:,a)=W*(z+dt*(f(z)+dist(:,a)+B*U(:,a)));
end
Y=C*Z; F=Z(1:n,:);
fprintf('Peak final error on all sensors %.4g\n',max(abs(Y(:,end)-R(:,end))))
Y=Y(show,:); R=R(show,:); U=U(show,:);

show=1:size(Y,1);
disp('Peak absolute error over last tenth, all outputs');
disp(max(abs(Y(:,end-floor(numel(t)/10):end)-R(:,end-floor(numel(t)/10):end)),[],2));
if exist('companionCheck','var') && isequal(companionCheck,true), return; end
figure('Color','w');
subplot(3,1,1); plot(t,Y(show,:)',t,R(show,:)','--','LineWidth',1.2); grid on; title('Output (solid) and target (dashed)');
subplot(3,1,2); plot(t,(Y(show,:)-R(show,:))'); grid on; title('Output minus target');
subplot(3,1,3); plot(t,U(show,:)'); grid on; title('Control'); xlabel('Time');

%% Tracking movie
% Green dot: computed output. Red ring: reference. Close to stop.
% For averages, blue and gold denote positive and negative contributions.
% Choose the target baseline to see the signed tracking error.
trY=Y(show,:); trR=R(show,:); trF=F;
trP=cell(1,size(trY,1)); trS=trP; trLabel=trP;
trPos=[]; trMarks={}; trShape=[]; trX=[];
trShape=[nx ny];
[trS{1},trP{1}]=stepsForMean(F(nx:nx:end,:)); trLabel{1}='Right edge, bottom to top'; trMarks={[nx 1;nx ny]};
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
function [s,p]=stepsForMean(a)
edges=linspace(0,1,size(a,1)+1); s=reshape([edges(1:end-1);edges(2:end)],[],1);
p=repelem(a,2,1);
end
