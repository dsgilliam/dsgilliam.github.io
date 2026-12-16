% Example — Vibration Regulation of a 2D Plate
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 86–92
% We consider a circular plate of radius R subjected to a distributed load that varies with time. The load is radially symmetric and acts over the entire plate. Let q(x,t) be the vertical displacement. We assume that the plate is initially at rest and that the displacement and its Laplacian vanish along the rim.
% Two additional loads act over portions of the plate shown in Fig. 3.8. Their amplitudes are the controls. We measure the displacement at the center and the average displacement along a circular arc. We wish to reject the disturbance at both outputs. With R = 2 and the coefficients of (3.38)–(3.40) set to unity, the problem takes the following form.
% Base MATLAB. Amplitudes use Re(a exp(i omega t)), so a=-i means sine.
% Columns of ref and dist correspond to omega. Add columns to add harmonics.
clearvars -except companionCheck;
omega=[3.141592653589793];
ref=[0; ...
0];
dist=[1; ...
0+1i];
tf=15; t=linspace(0,tf,501);
% Model: zdot=A*z+B*[control; disturbance], y=C*z, view=H*z
R=2; rho=1; EI=1; delta=1; N=9; orders=0:2:12;
s=((1:900)-.5)*R/900; [x,y]=meshgrid(linspace(-R,R,129));
[theta,radius]=cart2pol(x,y); arcModes=[]; P=[]; b=[]; c=[]; lambda=[];
for ell=orders
    % Bracket the first N positive zeros of J_ell.
    rootGrid=.1:.1:(N+ell+2)*pi; f=besselj(ell,rootGrid);
    ix=find(f(1:end-1).*f(2:end)<0);
    angleInt=@(t,width) integral(@(v) cos(ell*v),t-width/2,t+width/2);
    for j=1:N
        a=fzero(@(v)besselj(ell,v),rootGrid(ix(j):ix(j)+1));
        norm2=pi*R^2*besselj(ell+1,a)^2/(1+(ell>0));
        proj=@(v) sum(besselj(ell,a*s/R).*v.*s)*R/900/norm2;
        for p=1:2
            v=(abs(3*s/R-p-.5)<.5).*(6*s/R-2*p-1);
            row(p)=proj(v)*2*angleInt((p-1)*pi/2,pi/18);
        end
        e=(ell==0)*2*pi*proj(exp(-1i*4*pi*s/R));
        b(end+1,:)=[row real(e) imag(e)];
        c(end+1,:)=[ell==0 besselj(ell,2*a/3)*angleInt(3*pi/4,5*pi/9)/(5*pi/9)];
        angles=linspace(85,185,121)*pi/180;
        av=ones(120,1);
        if ell>0, av=(diff(sin(ell*angles))./(ell*diff(angles)))'; end
        arcModes(:,end+1)=besselj(ell,2*a/3)*av;
        p=besselj(ell,a*radius/R).*cos(ell*theta); p(radius>R)=0;
        P(:,end+1)=p(:); lambda(end+1)=(a/R)^2;
    end
end
n=numel(lambda); H=[P zeros(size(P))];
A=[zeros(n) eye(n); -EI/rho*diag(lambda.^2) -delta/rho*diag(lambda)];
B=[zeros(size(b));b/rho]; C=[c' zeros(2,n)];
z0=0*ones(size(A,1),1);
% Regulator equations frequency by frequency
m=size(C,1); n=size(A,1); Zhat=zeros(n,numel(omega)); Uhat=zeros(m,numel(omega));
for j=1:numel(omega)
    T=(1i*omega(j)*speye(n)-A)\full(B);
    G=C*T; Gu=G(:,1:m);
    if rcond(full(Gu))<1e-11, warning('Check control conditioning'); end
    Uhat(:,j)=Gu\(ref(:,j)-G(:,m+1:end)*dist(:,j));
    Zhat(:,j)=T*[Uhat(:,j);dist(:,j)];
end
fprintf('Peak harmonic residual %.3e\n',max(max(abs(C*Zhat-ref))));
if numel(Uhat)<100, disp('Control amplitudes (complex)'); disp(Uhat); end
% Exact step for the homogeneous transient
Q=exp(1i*omega(:)*t); R=real(ref*Q); U=real(Uhat*Q); Z=real(Zhat*Q);
E=expm(full(A)*(t(2)-t(1))); e=z0-Z(:,1);
for j=1:numel(t)
    Z(:,j)=Z(:,j)+e; e=E*e;
end
Y=C*Z; F=H*Z;

Rdisk=max(x(:));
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
trShape=[129 129]; trF=reshape(F,129,129,[]);
trF=reshape(permute(trF,[2 1 3]),129^2,[]);
trF(reshape(radius'>Rdisk,[],1),:)=NaN;
[trS{2},trP{2}]=stepsForMean(arcModes*Z(1:size(arcModes,2),:));
trS{2}=85+100*trS{2}; trLabel{2}='Observation arc (degrees)';
trMarks={ [65 65],65+(128/3)*[cos(angles(:)) sin(angles(:))] };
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
