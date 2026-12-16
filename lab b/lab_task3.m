%% Task 3: Rectifying homographies
clear; clc; close all;

labfolder = 'C:\Users\Oneit\Desktop\TSBB06\lab b';
addpath(labfolder);

im1 = imread(fullfile(labfolder,'dinosaur0.png'));
im2 = imread(fullfile(labfolder,'dinosaur5.png'));

load(fullfile(labfolder,'dino_Ps.mat'),'P');

C1 = P{1};
C2 = P{6};

[h,w,~] = size(im1);

%% 3.1 Select corresponding points

figure(1);
image([im1 im2]);
axis image;
set(gcf,'WindowState','maximized');
title('Select matching points in the two images');

[y1,y2] = correspondences_select(im1,im2);
assert(size(y1,2)>=4,'Select at least four matching pairs.');

% Convert the image points to homogeneous coordinates.
y1(end+1,:) = 1;
y2(end+1,:) = 1;

% Compute the fundamental matrix from the camera matrices.
c1 = null(C1);
e21 = C2*c1;
F21 = liu_crossop(e21)*C2*pinv(C1);

% Compute and normalize the epipolar lines.
l2 = F21*y1;
l1 = F21'*y2;

for k = 1:size(y1,2)
    l1(:,k) = l1(:,k)/norm(l1(1:2,k));
    l2(:,k) = l2(:,k)/norm(l2(1:2,k));
end

%% Display epipolar lines

figure(2); clf;

subplot(1,2,1);
image(im1);
axis image;
hold on;
title('Image 1: points and epipolar lines');

subplot(1,2,2);
image(im2);
axis image;
hold on;
title('Image 2: points and epipolar lines');

for k = 1:size(y1,2)
    subplot(1,2,1);
    plot(y1(1,k),y1(2,k),'ro');
    drawline(l1(:,k));

    subplot(1,2,2);
    plot(y2(1,k),y2(2,k),'ro');
    drawline(l2(:,k));
end

% Compute point-to-line distances in pixels.
distance1_pixels = abs(sum(y1.*l1,1));
distance2_pixels = abs(sum(y2.*l2,1));

% Compute the epipoles.
[U,~,V] = svd(F21);

e12 = V(:,3);
e12 = e12/e12(3);

e21 = U(:,3);
e21 = e21/e21(3);

% Check whether each epipole lies on its image's epipolar lines.
incidence1 = max(abs(e12'*l1));
incidence2 = max(abs(e21'*l2));

%% Values for Section 3.1

fprintf('\n--- Section 3.1 ---\n');
fprintf('Image width: %d pixels; height: %d pixels\n',w,h);

fprintf('Epipole in image 1: (%.3f, %.3f)\n',e12(1),e12(2));
fprintf('Epipole in image 2: (%.3f, %.3f)\n',e21(1),e21(2));

point_number = (1:size(y1,2))';

disp(table(point_number, distance1_pixels', distance2_pixels', ...
    'VariableNames', ...
    {'Point','Distance_image1_px','Distance_image2_px'}));

fprintf('Mean point-to-line distances: %.3f, %.3f pixels\n', ...
    mean(distance1_pixels),mean(distance2_pixels));

fprintf('Maximum point-to-line distances: %.3f, %.3f pixels\n', ...
    max(distance1_pixels),max(distance2_pixels));

fprintf('Maximum epipole-line incidence residuals: %.3e, %.3e\n', ...
    incidence1,incidence2);

%% 3.2 Find lambda

% Search a broad interval.
lambda = -5:0.01:5;
dist = LoopZhangDistortion(e12,e21,w,h,lambda);

[~,index] = min(dist);
lambda_coarse = lambda(index);

figure(3); clf;

subplot(2,1,1);
plot(lambda,dist);
set(gca,'YScale','log');
grid on;
xlabel('\lambda');
ylabel('Distortion');
title('Broad search');

subplot(2,1,2);
plot((lambda(1:end-1)+lambda(2:end))/2, ...
    diff(dist)./diff(lambda));
grid on;
xlabel('\lambda');
ylabel('Approximate derivative');

% Refine the search around the lowest sample.
lambda = lambda_coarse-0.02:0.0001:lambda_coarse+0.02;
dist = LoopZhangDistortion(e12,e21,w,h,lambda);

[minimum_distortion,index] = min(dist);
lmin = lambda(index);

figure(4); clf;

subplot(2,1,1);
plot(lambda,dist);
grid on;
xlabel('\lambda');
ylabel('Distortion');
title('Refined search');

subplot(2,1,2);
plot((lambda(1:end-1)+lambda(2:end))/2, ...
    diff(dist)./diff(lambda));
grid on;
xlabel('\lambda');
ylabel('Approximate derivative');

%% Construct the homographies

z = [lmin;1;0];

w1 = liu_crossop(e12)*z;%calculates the line passing through the epipole e12 in the direction selected by z.
w1 = w1/w1(3);

w2 = F21*z; %gives the corresponding epipolar line in image 2.
w2 = w2/w2(3);

Hp1 = [1 0 0;
       0 1 0;
       w1'];

Hp2 = [1 0 0;
       0 1 0;
       w2'];

vcp = 0;

Hr1 = [F21(3,2)-w1(2)*F21(3,3), ...
       w1(1)*F21(3,3)-F21(3,1), 0;
       F21(3,1)-w1(1)*F21(3,3), ...
       F21(3,2)-w1(2)*F21(3,3), F21(3,3)+vcp;
       0 0 1];

Hr2 = [w2(2)*F21(3,3)-F21(2,3), ...
       F21(1,3)-w2(1)*F21(3,3), 0;
       w2(1)*F21(3,3)-F21(1,3), ...
       w2(2)*F21(3,3)-F21(2,3), vcp;
       0 0 1];

H1 = Hr1*Hp1;
H2 = Hr2*Hp2;

% Compare the transformed fundamental matrix with the canonical form.
Frect = (H2')\F21/H1;
Frect = Frect/norm(Frect,'fro');

canonical = [0 0 0;
             0 0 -1;
             0 1 0]/sqrt(2);

rectification_error = min( ...
    norm(Frect-canonical,'fro'), ...
    norm(Frect+canonical,'fro'));

%% Values for Section 3.2

fprintf('\n--- Section 3.2 ---\n');
fprintf('Lambda at sampled minimum: %.4f\n',lmin);
fprintf('Minimum distortion: %.6f\n',minimum_distortion);

if index>1 && index<numel(dist)
    derivative_left = ...
        (dist(index)-dist(index-1))/ ...
        (lambda(index)-lambda(index-1));

    derivative_right = ...
        (dist(index+1)-dist(index))/ ...
        (lambda(index+1)-lambda(index));

    fprintf('Derivative immediately left of minimum: %.6f\n', ...
        derivative_left);

    fprintf('Derivative immediately right of minimum: %.6f\n', ...
        derivative_right);
end

disp('Normalized transformed fundamental matrix:');
disp(Frect);

fprintf('Rectification verification error: %.3e\n', ...
    rectification_error);

%% 3.3 Rectify the images

% Check vertical orientation.
centre = [(w+1)/2;(h+1)/2];
direction = map_points(H1,[centre centre+[0;1]]);

if direction(2,2)<direction(2,1)
    Hflip = diag([1 -1 1]);
    H1 = Hflip*H1;
    H2 = Hflip*H2;
end

% Compute a common translation from the transformed image corners.
oldcorners = [1 w w 1;
              1 1 h h];

newcorners1 = map_points(H1,oldcorners);
newcorners2 = map_points(H2,oldcorners);

mincol = min([newcorners1(1,:) newcorners2(1,:)]);
minrow = min([newcorners1(2,:) newcorners2(2,:)]);

T = [1 0 1-mincol;
     0 1 1-minrow;
     0 0 1];

% Compute a common scaling.
newcorners1 = map_points(T*H1,oldcorners);
newcorners2 = map_points(T*H2,oldcorners);

maxcol = max([newcorners1(1,:) newcorners2(1,:)]);
maxrow = max([newcorners1(2,:) newcorners2(2,:)]);

T = diag([w/maxcol h/maxrow 1])*T;

% Resample the images.
imr1 = image_resample(double(im1),T*H1,h,w);
imr2 = image_resample(double(im2),T*H2,h,w);

% Transform the selected points.
points1_rectified = map_points(T*H1,y1(1:2,:));
points2_rectified = map_points(T*H2,y2(1:2,:));

row_difference_pixels = ...
    points1_rectified(2,:)-points2_rectified(2,:);

figure(5); clf;
image(uint8([imr1 imr2]));
axis image;
hold on;
title('Rectified images and corresponding points');

plot(points1_rectified(1,:),points1_rectified(2,:),'ro');
plot(points2_rectified(1,:)+w,points2_rectified(2,:),'ro');

%% Values for Section 3.3

fprintf('\n--- Section 3.3 ---\n');

disp('Common scaling and translation matrix T:');
disp(T);

disp(table(point_number, ...
    points1_rectified(2,:)', ...
    points2_rectified(2,:)', ...
    row_difference_pixels', ...
    'VariableNames', ...
    {'Point','Row_image1','Row_image2','Row_difference_px'}));

fprintf('Mean absolute row difference: %.3f pixels\n', ...
    mean(abs(row_difference_pixels)));

fprintf('Maximum absolute row difference: %.3f pixels\n', ...
    max(abs(row_difference_pixels)));
