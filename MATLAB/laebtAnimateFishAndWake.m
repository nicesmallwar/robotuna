function laebtAnimateFishAndWake(W,P)

    gammaScale = max(abs(W.GammaShed));
    if gammaScale < eps
        gammaScale = 1;
    end

    nVortMax = 0;
    for kk = 1:numel(W.pos)
        nVortMax = max(nVortMax,size(W.pos{kk},1));
    end
    nVortMax = max(nVortMax,1);

    fig = figure('Name','LAEBT fish with visual point-vortex wake', ...
                 'NumberTitle','off');
    ax = axes('Parent',fig);
    hold(ax,'on');

    hFish = plot(ax,nan,nan,'k-o','LineWidth',4,'MarkerFaceColor','k');
    hTail = plot(ax,nan,nan,'ks','MarkerFaceColor','w');

    xV = nan(nVortMax,1);
    zV = nan(nVortMax,1);
    cV = zeros(nVortMax,1);
    hVort = scatter(ax,xV,zV,P.plot.vortexMarkerSize,cV,'filled');

    xlabel(ax,'$x$ [m]');
    ylabel(ax,'$z$ [m]');
    title(ax,'Point-vortex wake: colour represents circulation $\\Gamma$');
    colormap(ax,blueWhiteRed(256));
    colorbar(ax);
    clim(ax,[-gammaScale,gammaScale]);

    set(ax,'YLim',P.plot.zWindow,'YLimMode','manual','XLimMode','manual');
    xSpan = diff(P.plot.xWindow);
    zSpan = diff(P.plot.zWindow);
    pbaspect(ax,[xSpan zSpan 1]);

    q0 = W.X(1:P.n_link+2,1);
    nodes0 = fishNodes(q0,P);
    set(ax,'XLim',nodes0(1,1)+P.plot.xWindow);
    drawnow;

    for k = 1:P.plot.frameSkip:numel(W.t)
        if ~isgraphics(fig) || ~isgraphics(ax)
            return
        end

        q = W.X(1:P.n_link+2,k);
        nodes = fishNodes(q,P);
        pos = W.pos{k};
        gamma = W.gamma{k};

        set(hFish,'XData',nodes(1,:),'YData',nodes(2,:));
        set(hTail,'XData',nodes(1,end),'YData',nodes(2,end));

        xV(:) = nan;
        zV(:) = nan;
        cV(:) = 0;
        nv = size(pos,1);
        if nv > 0
            xV(1:nv) = pos(:,1);
            zV(1:nv) = pos(:,2);
            cV(1:nv) = gamma(:);
        end
        set(hVort,'XData',xV,'YData',zV,'CData',cV);

        if P.plot.followFish
            set(ax,'XLim',nodes(1,1)+P.plot.xWindow);
        end
        % YLim is intentionally never modified inside the loop.

        % Updating the figure name does not replace axes children.
        set(fig,'Name',sprintf('LAEBT wake | t = %.2f s | circulation balance = %.2e m^2/s', ...
            W.t(k),W.GammaTotal(k)));

        drawnow limitrate nocallbacks;
        pause(0.01);
    end
end

function cmap = blueWhiteRed(n)
    if nargin < 1
        n = 256;
    end
    nHalf = floor(n/2);
    r1 = linspace(0,1,nHalf).';
    g1 = linspace(0,1,nHalf).';
    b1 = ones(nHalf,1);
    r2 = ones(n-nHalf,1);
    g2 = linspace(1,0,n-nHalf).';
    b2 = linspace(1,0,n-nHalf).';
    cmap = [r1,g1,b1;r2,g2,b2];
end

function nodes = fishNodes(q,P)
    theta = q(3:end);
    [tVec,~] = linkFrames(theta);
    nodes = zeros(2,P.n_link+1);
    nodes(:,1) = q(1:2);
    for i = 1:P.n_link
        nodes(:,i+1) = nodes(:,i)+P.l_vec(i)*tVec(i,:).';
    end
end


function [tVec,nVec] = linkFrames(theta)
% Rows contain tangent and normal vectors of each link.
    tVec = [cos(theta),sin(theta)];
    nVec = [-sin(theta),cos(theta)];
end

