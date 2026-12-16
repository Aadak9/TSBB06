%% Task 4: Fundamental matrix and eight-point algorithm
clear; clc; close all;

labfolder = 'C:\Users\Oneit\Desktop\TSBB06\lab b';
addpath(labfolder);

im1 = imread(fullfile(labfolder,'dinosaur0.png'));
im2 = imread(fullfile(labfolder,'dinosaur5.png'));

load(fullfile(labfolder,'dino_Ps.mat'),'P');

C1 = P{1};
C2 = P{6};

% Compute the fundamental matrix from the camera matrices.
c1 = null(C1);
e21 = C2*c1;
F21 = liu_crossop(e21)*C2*pinv(C1);

%% Select corresponding points

figure(1);
set(gcf,'WindowState','maximized');

[y1,y2] = correspondences_select(im1,im2);

assert(size(y1,2)>=8, ...
    'Select at least eight matching pairs.');

% Convert the image points to homogeneous coordinates.
y1(end+1,:) = 1;
y2(end+1,:) = 1;

N = size(y1,2);

%% Estimate the fundamental matrix

% Capture the function's printed output; print values below instead.
%function_output = evalc('F = fmatrix_nn8pa(y1,y2);');
F = fmatrix_n8pa(y1,y2);

% Build the same data matrix used by the supplied function.
A = zeros(N,9);

for k = 1:N
    A(k,:) = reshape(y2(:,k)*y1(:,k)',1,9);
end

singular_values = svd(A);

% Include the implicit zero for an 8-by-9 matrix.
if N == 8
    singular_values = [singular_values; 0];
end

fprintf('\n--- Data matrix ---\n');
fprintf('Number of matching point pairs: %d\n',N);
fprintf('Size of A: %d by %d\n',size(A,1),size(A,2));

singular_value_number = (1:numel(singular_values))';

disp(table(singular_value_number,singular_values, ...
    'VariableNames',{'Number','Singular_value'}));

fprintf('Singular values at higher precision:\n');
fprintf('%.12e\n',singular_values);

%% Compare normalized matrices

F_normalized = F/norm(F,'fro');
F21_normalized = F21/norm(F21,'fro');

matrix_difference = min( ...
    norm(F_normalized-F21_normalized,'fro'), ...
    norm(F_normalized+F21_normalized,'fro'));

fprintf('\n--- Fundamental matrices ---\n');

disp('Normalized estimated F:');
disp(F_normalized);

disp('Normalized camera-derived F21:');
disp(F21_normalized);

fprintf('Normalized matrix difference, allowing either sign: %.6e\n', ...
    matrix_difference);

%% Compute and plot the epipolar lines

matrices = {F,F21};
labels = {'Estimated F','Camera-derived F21'};

distance1_pixels = zeros(2,N);
distance2_pixels = zeros(2,N);

for j = 1:2

    % Map points to epipolar lines in the opposite image.
    l2 = matrices{j}*y1;
    l1 = matrices{j}'*y2;

    % Normalize so point-to-line distances are measured in pixels.
    for k = 1:N
        l1(:,k) = l1(:,k)/norm(l1(1:2,k));
        l2(:,k) = l2(:,k)/norm(l2(1:2,k));
    end

    figure(j+1); clf;

    subplot(1,2,1);
    image(im1);
    axis image;
    hold on;
    title([labels{j}, ': image 1']);

    subplot(1,2,2);
    image(im2);
    axis image;
    hold on;
    title([labels{j}, ': image 2']);

    for k = 1:N
        subplot(1,2,1);
        plot(y1(1,k),y1(2,k),'ro');
        drawline(l1(:,k));

        subplot(1,2,2);
        plot(y2(1,k),y2(2,k),'ro');
        drawline(l2(:,k));
    end

    distance1_pixels(j,:) = abs(sum(y1.*l1,1));
    distance2_pixels(j,:) = abs(sum(y2.*l2,1));
end

%% Print point-to-line distances

fprintf('\n--- Point-to-line distances ---\n');

point_number = (1:N)';

disp(table(point_number, ...
    distance1_pixels(1,:)', ...
    distance2_pixels(1,:)', ...
    distance1_pixels(2,:)', ...
    distance2_pixels(2,:)', ...
    'VariableNames', ...
    {'Point','F_image1_px','F_image2_px', ...
     'F21_image1_px','F21_image2_px'}));

mean_image1 = mean(distance1_pixels,2);
mean_image2 = mean(distance2_pixels,2);

combined_distances = [distance1_pixels distance2_pixels];

mean_both_images = mean(combined_distances,2);
maximum_distance = max(combined_distances,[],2);

matrix_name = labels';

disp(table(matrix_name,mean_image1,mean_image2, ...
    mean_both_images,maximum_distance, ...
    'VariableNames', ...
    {'Matrix','Mean_image1_px','Mean_image2_px', ...
     'Mean_both_images_px','Maximum_distance_px'}));

