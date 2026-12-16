% Example — 2D Burgers’ Equation MIMO
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 254–258
% We consider a boundary controlled two-dimensional Burgers’ system on a rectangle. Disturbances enter through mixed boundary conditions on the left and lower sides. The controls act along the right and upper sides. The observations are the traces of the state on these same two sides.
% We wish to prescribe the spatial variation of the observed state along each controlled side. The prescribed profiles are independent of time, whereas the disturbances travel along the other two sides. Since the state is a vector, we prescribe both components of each trace and apply a vector-valued control along each side.
clearvars -except companionCheck;
nx=16; ny=16; dt=0.002; tf=5; t=0:dt:tf; nt=numel(t);
h=1/ny; n=nx*ny;
[X,Yg]=ndgrid(((1:nx)-.5)*h,((1:ny)-.5)*h);
x=X(:); y=Yg(:); left=x<h; right=x>max(x)-h/2;
bot=y<h; top=y>max(y)-h/2;
D=@(n) diff(eye(n))/h; L=@(n) -D(n)'*D(n);
A=kron(eye(ny),L(nx))+kron(L(ny),eye(nx));
grad1=@(n) (diag(ones(n-1,1),1)-diag(ones(n-1,1),-1)+diag([1 zeros(1,n-2) -1]))/(2*h);
Dx=kron(eye(ny),grad1(nx)); Dy=kron(grad1(ny),eye(nx));
% One control per edge cell. The common corner is assigned to the right.
A=A-diag((left+2*bot+.5*right+.25*top)/h);
ids=[find(right); find(top & ~right)]; I=eye(n); C=I(ids,:); B=C'/h;
q=@(s) .5*(tanh((s-.2)/.04)-tanh((s-.55)/.04));
rr=[q(y(right)); 2*q(x(top & ~right))];
z0=3*cos(2*pi*x.*y);
dist=(5*left.*cos(2*pi*(y-t))+10*bot.*cos(2*pi*(x-t)))/h;
A=blkdiag(A,A); B=blkdiag(B,B); C=blkdiag(C,C);
rr=[rr;-rr]; dist=[dist;dist]; z0=[z0;3*sin(2*pi*x.*y)];
u1=@(z) z(1:n,:); u2=@(z) z(n+1:end,:);
adv=@(z,w) -u1(z).*(Dx*w)-u2(z).*(Dy*w);
f=@(z) [adv(z,u1(z));adv(z,u2(z))];
M=eye(size(A))-dt*A; W=M\eye(size(A));
Z=zeros(size(A,1),nt); Z(:,1)=z0;
m=size(C,1); K=[M -dt*B;C zeros(m)]\eye(size(A,1)+m);
xi=0*z0; U=zeros(m,nt); R=repmat(rr,1,nt);
for a=2:nt
    v=K*[xi+dt*(f(xi)+dist(:,a));rr];
    xi=v(1:numel(z0)); U(:,a)=v(numel(z0)+1:end);
end
show=[6 ny+6];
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
trMarks={[nx 6],[6 ny]};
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
