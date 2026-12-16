% Example — Control of a Linearized Stokes Flow in 2 Dimensions
% A Practical Guide to Geometric Regulation for Distributed Parameter Systems, pp. 92–99
% We consider a two-dimensional channel which divides into two branches of equal width, inclined at angles of 30° above and below the axis of the main channel. An incompressible viscous fluid occupies the region shown in Fig. 3.18. In this section we neglect the convective term in the momentum equation. We return to the nonlinear problem in Section 5.2.
% A prescribed normal stress at the first opening acts as a disturbance. We control the normal stress at the second opening and measure the scaled outward flux at the third. Our objective is to track a signal of frequency one while rejecting a disturbance of frequency two.
% Reduced model. 12 odd transverse modes per branch, ρ=1000 and μ=0.1. The common pressure is the average of the port pressures, enforcing zero net flux. The three curves show fully developed profiles in port order. Junction vortices and the fork angle are omitted.
% Base MATLAB. Amplitudes use Re(a exp(i omega t)), so a=-i means sine.
% Columns of ref and dist correspond to omega. Add columns to add harmonics.
clearvars -except companionCheck;
omega=[0 1 2];
ref=[10 -0-10i 0];
dist=[25 0 -0-12i];
tf=20; t=linspace(0,tf,501);
% Model: zdot=A*z+B*[control; disturbance], y=C*z, view=H*z
N=12; L=.1; width=.02; mu=.1; rho=1000; scale=1e4;
j=(1:2:2*N-1)'; x=linspace(0,1,81);
A=-kron(eye(3),diag(mu/rho*(pi*j/width).^2));
J=eye(3)-ones(3)/3;
B=kron(J(:,[2 1]),4./(pi*j*rho*L));
C=[zeros(1,2*N) -scale*2*width./(pi*j')];
H=kron(eye(3),sin(pi*x'*j'));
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
trX=x;
modesOut=pi*(1:2:2*N-1); weightsOut=80*scale*width*diff(cos((0:80)'/80*modesOut),1,1)./modesOut;
[trS{1},trP{1}]=stepsForMean(weightsOut*Z(2*N+1:3*N,:)); trLabel{1}='Scaled velocity across outlet';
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
