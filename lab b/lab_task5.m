%% Task 5: Triangulation
% Triangulation finds a point's 3D position from its positions in two images,
% using the known camera matrices.


clear; clc; close all;

% Specify the folder containing the data and helper functions.
labfolder = 'C:\Users\Oneit\Desktop\TSBB06\lab b';
addpath(labfolder);

% Load:
% x       - true 3D positions, stored as homogeneous coordinates [X;Y;Z;W].
% y1, y2  - matching image points, stored as homogeneous coordinates.
%           Each column in y1 and y2 represents the same physical point.
% im1,im2 - the two camera images.
% C1, C2  - camera matrices that map 3D points to image coordinates.
load(fullfile(labfolder,'tridata.mat'), ...
    'x','y1','y2','im1','im2','C1','C2');

%% Display the images and observed points

figure(1);

% Place the two images next to each other.
image([im1 im2]);

% Use equal horizontal and vertical units so the images are not stretched.
axis image;

% Display the images using 256 shades of grey.
colormap(gray(256));

% Keep the images visible when adding the point markers.
hold on;
title('Images and observed points');

% Each column contains one observed image point.
for k = 1:size(y1,2)

    % For this dataset, coordinate 1 is the row and coordinate 2 is
    % the column. MATLAB's plot expects horizontal position first,
    % so we plot coordinate 2 before coordinate 1.
    % 'ro' draws a red circle.
    plot(y1(2,k),y1(1,k),'ro');

    % Shift the second image's horizontal coordinates by the width of
    % image 1, since image 2 is displayed to its right.
    plot(y2(2,k)+size(im1,2),y2(1,k),'ro');
end

hold off;

%% Reconstruct the 3D points

% Count the number of matching point pairs.
N = size(y1,2);

% Reserve space for the reconstructed points.
% Each column will contain one homogeneous 3D point [X;Y;Z;1].
xrec = zeros(4,N);

for k = 1:N

    % Use the point's positions in both images and the two camera matrices
    % to estimate its 3D position.
    % prepQ12 solves the linear triangulation equations using SVD.
    xrec(:,k) = prepQ12(y1(:,k),y2(:,k),C1,C2);
end

% Stop if any reconstructed coordinate is NaN or infinite.
% xrec(:) collects all entries into one column for checking.
assert(all(isfinite(xrec(:))), ...
    'Triangulation returned a nonfinite point.');

% Convert the true points from [X;Y;Z;W] to [X/W;Y/W;Z/W].
% This gives ordinary Cartesian 3D coordinates.
xtrue = vgg_get_nonhomg(x);

%% Compare the true and reconstructed shapes

% Open Figure 2 and remove any previous contents.
figure(2); clf;

% Plot the true 3D positions as blue circles.
plot3(xtrue(1,:),xtrue(2,:),xtrue(3,:),'bo');

hold on;

% Plot the reconstructed positions as red dots.
% prepQ12 has already divided by the fourth coordinate, so the first
% three rows of xrec contain ordinary X, Y, and Z coordinates.
plot3(xrec(1,:),xrec(2,:),xrec(3,:),'r.');

hold off;

% Use the same length scale along all three axes.
axis equal;
grid on;

xlabel('X [mm]');
ylabel('Y [mm]');
zlabel('Z [mm]');
title('True and reconstructed 3D points');
legend('True points','Reconstructed points');

%% Calculate the 3D reconstruction errors

% Calculate the distance from each reconstructed point to its true position.
%
% xrec(1:3,:) - xtrue : differences in X, Y, and Z.
% .^2                 : square each coordinate difference.
% sum(...,1)          : add the three squared differences for each point.
% sqrt(...)           : obtain the Euclidean distance in millimetres.
%
% Each entry of error3D_mm is the error for one reconstructed point.
error3D_mm = sqrt(sum((xrec(1:3,:)-xtrue).^2,1));

% Average distance between reconstructed and true positions.
mean_error3D_mm = mean(error3D_mm);

% Sample standard deviation: how much the error distances vary
% between points. MATLAB uses the N-1 denominator by default.
std_error3D_mm = std(error3D_mm);

%% Calculate the reprojection errors

% Reprojection predicts where a reconstructed 3D point appears in an image.
% Multiplying by the camera matrix gives homogeneous image coordinates.
% vgg_get_nonhomg divides by the last coordinate to give ordinary 2D
% coordinates, measured in pixels.
projected1 = vgg_get_nonhomg(C1*xrec);
projected2 = vgg_get_nonhomg(C2*xrec);

% Convert the original observed image points to ordinary 2D coordinates.
observed1 = vgg_get_nonhomg(y1);
observed2 = vgg_get_nonhomg(y2);

% For each image, calculate the distance between the predicted position
% and the original observed position.
% Each distance uses both image-coordinate differences:
% sqrt(horizontal_difference^2 + vertical_difference^2).
error1_pixels = sqrt(sum((projected1-observed1).^2,1));
error2_pixels = sqrt(sum((projected2-observed2).^2,1));

% Calculate the average reprojection error and its variation in image 1.
mean_reprojection1_pixels = mean(error1_pixels);
std_reprojection1_pixels = std(error1_pixels);

% Calculate the same measurements for image 2.
mean_reprojection2_pixels = mean(error2_pixels);
std_reprojection2_pixels = std(error2_pixels);

%% Relevant numerical outputs

% Print the number of reconstructed points.
% \n starts a new line; %d prints an integer.
fprintf('\n--- Task 5 ---\n');
fprintf('Number of reconstructed points: %d\n',N);

% Print the 3D errors in millimetres.
% %.6f displays a number with six decimal places.
fprintf('\n3D reconstruction error:\n');
fprintf('Mean: %.6f mm\n',mean_error3D_mm);
fprintf('Standard deviation: %.6f mm\n',std_error3D_mm);

% Print the reprojection errors for image 1 in pixels.
fprintf('\nImage 1 reprojection error:\n');
fprintf('Mean: %.6f pixels\n',mean_reprojection1_pixels);
fprintf('Standard deviation: %.6f pixels\n', ...
    std_reprojection1_pixels);

% Print the reprojection errors for image 2 in pixels.
fprintf('\nImage 2 reprojection error:\n');
fprintf('Mean: %.6f pixels\n',mean_reprojection2_pixels);
fprintf('Standard deviation: %.6f pixels\n', ...
    std_reprojection2_pixels);
