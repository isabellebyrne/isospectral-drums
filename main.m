clear; clc; close all;

Hmax = 0.08;
max_lambda = 1000;
lambdaRange = [0 max_lambda];
num_lambda = 20;
mode_idx = 9;
run_FEA(Hmax, lambdaRange, num_lambda, mode_idx, 1);


Hmax_list = [0.30 0.20 0.15 0.10 0.07 0.05];
runMultiFEA(Hmax_list, lambdaRange, num_lambda)


function runMultiFEA(Hmax_list, lambdaRange, num_lambda)
    drum1 = [0 0 2 2 3 2 1 1 0;
             0 1 3 2 2 1 1 0 0];
    drum2 = [1 0 0 2 2 3 2 1 1;
             0 1 2 2 3 2 1 1 0];
    
    err_max = zeros(numel(Hmax_list),1);
    nElem   = zeros(numel(Hmax_list),1);
    
    for i = 1:numel(Hmax_list)
        H = Hmax_list(i);
        fprintf('=== Hmax = %.4f ===\n', H);
    
        [lambda1, ~, model1] = local_drum_solve(drum1, H, lambdaRange, 0);
        [lambda2, ~, ~] = local_drum_solve(drum2, H, lambdaRange, 0);
    
        lambda1 = sort(lambda1);
        lambda2 = sort(lambda2);
    
        Nshow = min([num_lambda, numel(lambda1), numel(lambda2)]);
        abs_diff = abs(lambda1(1:Nshow) - lambda2(1:Nshow));
    
        err_max(i) = max(abs_diff); 
        nElem(i) = size(model1.Mesh.Elements,2);
    end
    
    %error vs mesh size
    figure;
    plot(Hmax_list, err_max, '-o','LineWidth',1.5);
    grid on;
    xlabel('H (mesh size)');
    ylabel('max error');
    title('Max eigenvalue difference vs mesh size');
    
    %error vs number of elements
    figure;
    plot(nElem, err_max, '-o','LineWidth',1.5);
    grid on;
    xlabel('Number of elements (Drum 1)');
    ylabel('max error');
    title('Max eigenvalue difference vs mesh resolution');
end 


function run_FEA(Hmax, lambdaRange, num_lambda, mode_idx, showPlots)
    drum1 = [0 0 2 2 3 2 1 1 0;
             0 1 3 2 2 1 1 0 0];
    drum2 = [1 0 0 2 2 3 2 1 1;
             0 1 2 2 3 2 1 1 0];
    
    [lambda1, phi1, model1] = local_drum_solve(drum1, Hmax, lambdaRange, showPlots);
    [lambda1, idx1] = sort(lambda1);
    phi1 = phi1(:, idx1);
    
    [lambda2, phi2, model2] = local_drum_solve(drum2, Hmax, lambdaRange,showPlots);
    [lambda2, idx2] = sort(lambda2);
    phi2 = phi2(:, idx2);
    
    Nshow = min([num_lambda, numel(lambda1), numel(lambda2)]);
    k = (1:Nshow).';
    
    abs_diff = abs(lambda1(1:Nshow) - lambda2(1:Nshow));
    rel_diff = abs_diff ./ max(abs(lambda1(1:Nshow)), abs(lambda2(1:Nshow)));
    
    T = table(k, lambda1(1:Nshow), lambda2(1:Nshow), abs_diff, rel_diff, ...
        'VariableNames', {'k','lambda1','lambda2','abs_diff','rel_diff'});
    
    disp('Comparison of first eigenvalues (Drum 1 vs Drum 2):');
    disp(T);
    
    %lambda1 vs lambda2
    figure;
    plot(lambda1, lambda2, 'o');
    grid on; axis equal; axis tight;
    xlabel('\lambda_i (Drum 1)');
    ylabel('\lambda_i (Drum 2)');
    title(sprintf('Eigenvalue comparison: Drum 1 vs Drum 2, $\\lambda_i$ for $i \\in [1, %d]$', numel(lambda1)), 'Interpreter','latex');
    hold on;
    plot(lambdaRange, lambdaRange, 'k--');
    hold off;
    
    %eigenmodes
    figure;
    pdeplot(model1, "XYData", phi1(:,mode_idx), "ZData", phi1(:,mode_idx));
    title(sprintf('Drum 1, mode %d, \\lambda = %.4f', mode_idx, lambda1(mode_idx)));
    axis equal; axis tight; view(3);
    
    figure;
    pdeplot(model2, "XYData", phi2(:,mode_idx), "ZData", phi2(:,mode_idx));
    title(sprintf('Drum 2, mode %d, \\lambda = %.4f', mode_idx, lambda2(mode_idx)));
    axis equal; axis tight; view(3);
end


function [lambda, phi, model] = local_drum_solve(XY, Hmax, lambdaRange, showPlots)
    x = XY(1, :);
    y = XY(2, :);
    pgon = polyshape(x, y);

   %plot domain
    if showPlots
        figure; 
        plot(pgon); axis equal; axis tight; grid on;
        title('Polygon domain');
    end

    TR = triangulation(pgon);
    nodes = TR.Points';
    elements = TR.ConnectivityList';
    
    model = createpde();
    geometryFromMesh(model, nodes, elements);
    
    %plot geometry edges
    if showPlots
        figure;
        pdegplot(model, "EdgeLabels", "on"); axis equal; axis tight;
        title('Geometry with edge labels');
    end

    generateMesh(model, "Hmax", Hmax);

    %plot mesh
    if showPlots
        figure;
        pdemesh(model); axis equal; axis tight;
        title('FEM mesh');
    end

    specifyCoefficients(model, "d", 1, "c", 1, "a", 0, 'm', 0, 'f', 0);
    applyBoundaryCondition(model, "dirichlet", "Edge", 1:model.Geometry.NumEdges, "u", 0);
    results = solvepdeeig(model, lambdaRange);
    lambda = results.Eigenvalues;
    phi = results.Eigenvectors;
end
