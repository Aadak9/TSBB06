close all;
clc;
clear;

load A
size(A)

%%SVD
[PC S] = svd(A);
PM = diag(S);

figure(1);
subplot(2,1,1);plot(PM, 'o');
subplot(2,1,2);plot(log(PM), 'o');

%{
Q:How many of the principal components M do you consider
to be significant for representing the signal? Why?
Answer:4 principal components appear to be what you need, the rest is 
probably noise since it is bascially zero.
%}

figure(2);

for M = 1:6
    subplot(3,2,M);
    plot(diff(PM((M+1):end)), 'o');
    title(sprintf('M = %d', M));
    xlabel('Index within remaining values');
    ylabel('Difference');
    grid on;
end

%{
Q: What value did you choose for M ? Was it the same as
before?
Answer: With M = 3, a large
difference remains between the fourth and fifth singular values.
With M = 4, only small differences of order 10^(-3) remain,
supporting the choice of four significant components.
%}

figure(3);plot(PC(:,1)'*A,PC(:,2)'*A,'o');axis('equal');

%{
Q: What can you say about the statistical properties of the
signal from this view, e.g., its distribution along the two principal compo-
nents?
Answer: For a small increase in the first component(x-axis),
the second component(y-axis) decreases, thus negatively correlated.
%}

m = mean(A,2);
A0 = A - m*ones(1,size(A,2));

[PC, S] = svd(A0);
PM = diag(S);

figure(4)
subplot(2,1,1);plot(PM,'o');
subplot(2,1,2);plot(log(PM),'o');

figure(5);
subplot(4,1,1);plot(PC(:,1)'*A0,PC(:,2)'*A0,'o');axis('equal')
subplot(4,1,2);plot(PC(:,2)'*A0,PC(:,3)'*A0,'o');axis('equal')
subplot(4,1,3);plot(PC(:,3)'*A0,PC(:,4)'*A0,'o');axis('equal')
subplot(4,1,4);plot(PC(:,4)'*A0,PC(:,5)'*A0,'o');axis('equal')

eigenvalues = PM.^2;
residual_error = sum(eigenvalues) - cumsum(eigenvalues);

figure(6);
plot(1:length(PM), residual_error, 'o');
xlabel('Number of principal components');
ylabel('Residual error');
grid on;

%{
Q: How many principal components do you believe to be sig-
nificant in this case? Why?

Answer: Three principal components appear significant. The residual
error drops sharply up to M = 3, after which additional components
provide only a small improvement.

Q: Is it the same number as before, when the mean was not
subtracted? Why

Answer: No, previously four components were significant, while now
three are sufficient. The nonzero mean contributed an additional
significant direction. After subtracting it, only three significant
components are needed to describe the variation around the mean.
%}


figure(7);
plot3(PC(:,1)'*A0, PC(:,2)'*A0, PC(:,3)'*A0, 'o');
axis('equal');
 
%{
Q: QUESTION: Given the observations that you have made during the anal-
ysis of this signal, how would you describe its distribution?

Answer: The points form a cloud around zero, with more spread along
PC1 and PC2 than PC3. Most points are near the centre, suggesting
a roughly Gaussian distribution.
%}

%{
Q: Try to suggest some other strategy for determining the num-
ber of significant principal components M.

Answer: TODO
%}


%{
Q: Plot the data matrix A0 using mesh or imagesc. Is it possible
 to make the same observation from these plots as you did using plot3?

Answer: No. These plots show the original measurements
for each sample, while plot3 shows the data along its three main
directions. The shape of the point cloud and its distribution are
therefore much easier to see in plot3.
%}
figure(8);
imagesc(A);
colorbar;
xlabel('Sample');
ylabel('Measurement');

figure(9);
mesh(A);
xlabel('Sample');
ylabel('Measurement');
zlabel('Value');

%% 3 Principal component analysis of images

im = double(imread('boat.png')); 
size(im)
figure(10);colormap('gray');imagesc(im);

N = 8;
A = im2col(im,[N N],'distinct');
size(A)

[PC, S] = svd(A);
PM = diag(S);

figure(11);
subplot(2,1,1);plot(PM, 'o');
subplot(2,1,2);plot(log(PM), 'o');

figure(12);colormap('gray');
for M=1:12
    c=PC(:,1:M)'*A; %Compute coordinates from blocks
    Arec=PC(:,1:M)*c; %Reconstruct blocks from coordinates
    imrec=col2im(Arec,[N N],size(im),'distinct'); %Reshape into image
    subplot(4,3,M);imagesc(imrec);axis('off'); %Display image
    title(sprintf('%d principal components', M)); % Set title
end

%{
Q: Choose at least 4 different images and investigate how many
principal components you would like to use to make a reasonable repre-
sentation of the image. Which images and how many components?

Answer:
%}

%{
Q: In which part of an image do you obtain a good representa-
tion of the original image, and where is it not as good?

Answer: Smooth areas, such as the sky and road, are represented well
because neighbouring pixels have similar values, which a few components
can describe. Fine details, textures and sharp edges need more components
to capture rapid changes between pixels. With only a few components,
these areas appear blurred or blocky.
%}


im = double(imread('middlebury.png'));
N = 8;
A = im2col(im, [N N], 'distinct');

[PC, S] = svd(A, 'econ');

% Compare different numbers of components
components = [6 8 12 16 20 24 32 48 64];

figure(13);
clf;
colormap('gray');

for k = 1:length(components)
    M = components(k);

    c = PC(:,1:M)' * A;
    Arec = PC(:,1:M) * c;
    imrec = col2im(Arec, [N N], size(im), 'distinct');

    % Show only the box containing the text
    textRegion = imrec(324:374, 296:378);

    subplot(3,3,k);
    imagesc(textRegion, [0 255]);
    axis image off;
    title(sprintf('%d principal components', M));
end
%{
Q: The image middlebury contains a white box with some text
on it. How many principal components are needed in order to represent
an image where you can read the text? Is this number something can you
can derive from the distribution of principal magnitudes?

Answer: Even with all 64 components, the text is difficult to read
because the original image has limited resolution. More components
make the letters clearer, but cannot restore details missing from
the original. The principal magnitudes alone cannot determine
whether the text is readable.
%}


%% 3.1 The principal components

figure(14);colormap('gray');
for cnt=1:6
subplot(2,3,cnt);h=mesh(reshape(PC(:,cnt),N,N));
set(h,'edgecolor','black');axis([1 N 1 N -0.5 0.5]);
title(sprintf('principal component %d',cnt));
end
%{
Q: Can you characterize the principal components in some sim-
ple way?

Answer: Overall brightness or change in brightness for each block
%}

N = 8;
M = 6;

% Compute principal components from cameraman
im1 = double(imread('cameraman.png'));
A1 = im2col(im1, [N N], 'distinct');
[PC1, ~] = svd(A1, 'econ');

% Reconstruct middlebury using cameraman's components
im2 = double(imread('middlebury.png'));
A2 = im2col(im2, [N N], 'distinct');

Arec = PC1(:,1:M) * (PC1(:,1:M)' * A2);
imrec1 = col2im(Arec, [N N], size(im2), 'distinct');

% Reconstruct middlebury using its own components for comparison
[PC2, ~] = svd(A2, 'econ');

Arec = PC2(:,1:M) * (PC2(:,1:M)' * A2);
imrec2 = col2im(Arec, [N N], size(im2), 'distinct');

figure(15);
colormap('gray');

subplot(1,3,1);
imagesc(im2, [0 255]); axis image off;
title('Original middlebury');

subplot(1,3,2);
imagesc(imrec1, [0 255]); axis image off;
title('6 components from cameraman');

subplot(1,3,3);
imagesc(imrec2, [0 255]); axis image off;
title('6 components from middlebury');
%{
Q: Is there a significant difference in the quality of the recon-
struction compared to when the principal components comes from the
same image? Why?

Answer: There is no large visible difference between the reconstructions.
The components describe patterns within 8 x 8 blocks, such as smooth
areas and edges, which occur in both images. Each middlebury block
gets its own weights for combining cameraman's components, so they
also work reasonably well here. Middlebury's own components minimise
its reconstruction error, but the improvement is not very noticeable.
%}

%% 3.2 Changing the block size

im = double(imread('middlebury.png'));
blockSizes = [4 8 16];
M = 6;

figure(16);
clf;
colormap('gray');

for k = 1:length(blockSizes)
    N = blockSizes(k);
    A = im2col(im, [N N], 'distinct');
    [PC, ~] = svd(A, 'econ');

    Arec = PC(:,1:M) * (PC(:,1:M)' * A);
    imrec = col2im(Arec, [N N], size(im), 'distinct');

    subplot(1,3,k);
    imagesc(imrec, [0 255]);
    axis image off;
    title(sprintf('%d x %d blocks, %d components', N, N, M));
end
%{
Q: What is the significant difference when the block size
changes? Why?

Answer: With six components, smaller blocks generally preserve more
detail, while larger blocks look more blurred and lose fine structure.
A 4 x 4 block has 16 pixel values, whereas a 16 x 16 block has 256.
Using only six components therefore keeps a much smaller fraction of
the available directions for larger blocks. Larger blocks also contain
more complex patterns, which need more components to represent well.
%}

im = double(imread('middlebury.png'));

% Reference: 8 x 8 blocks, 6 components
N = 8;
A = im2col(im, [N N], 'distinct');
[PC, ~] = svd(A, 'econ');

Arec = PC(:,1:6) * (PC(:,1:6)' * A);
imrec8 = col2im(Arec, [N N], size(im), 'distinct');

error8 = sqrt(mean((im(:) - imrec8(:)).^2));

% Find how many components 16 x 16 blocks need
N = 16;
A = im2col(im, [N N], 'distinct');
[PC, ~] = svd(A, 'econ');

for M = 1:size(PC,2)
    Arec = PC(:,1:M) * (PC(:,1:M)' * A);
    imrec16 = col2im(Arec, [N N], size(im), 'distinct');

    error16 = sqrt(mean((im(:) - imrec16(:)).^2));

    if error16 <= error8
        break;
    end
end

fprintf('8 x 8:  6 components, RMSE = %.3f\n', error8);
fprintf('16 x 16: %d components, RMSE = %.3f\n', M, error16);

% Compare the reconstructions
figure(17);
clf;
colormap('gray');

subplot(1,3,1);
imagesc(im, [0 255]); axis image off;
title('Original');

subplot(1,3,2);
imagesc(imrec8, [0 255]); axis image off;
title('8 x 8, 6 components');

subplot(1,3,3);
imagesc(imrec16, [0 255]); axis image off;
title(sprintf('16 x 16, %d components', M));
%{
Q: How many components do you need for block size 16 x 16 in
order to get the same quality in the reconstruction as with 6 components
with block size 8 x 8? Explain why.

Answer: Around 18 components are needed for middlebury when comparing
reconstruction errors. Larger blocks contain more pixels and more
complex patterns, so six components cannot capture as much detail.
More components are needed to reach a similar reconstruction quality.
%}

%% 3.3 PCA of synthetic images

im = double(imread('ploop.png'));
N = 8;
A = im2col(im, [N N], 'distinct');

[PC, S] = svd(A, 'econ');
PM = diag(S);

% Plot singular values and their logarithms
figure(18);
clf;
subplot(2,1,1);
plot(PM, 'o');
ylabel('Singular value');

subplot(2,1,2);
plot(log(PM), 'o');
ylabel('Log of singular value');
xlabel('Component number');

% Display the six largest principal components
figure(19);
clf;
for k = 1:6
    subplot(2,3,k);
    mesh(reshape(PC(:,k), N, N));
    title(sprintf('Principal component %d', k));
end
%{
Q: Is there any qualitative difference between the principal com-
ponents and principal values derived from this image compared to those
derived from natural images?

Answer: Ploop contains repeating bright and dark rings, so its
components show regular wave-like patterns. The circular symmetry
also explains why some components in different directions have nearly
equal singular values. Compared with the natural images, more energy
is spread across later components because of the rapid brightness
changes in the rings.
%}

N = 8;
M = 6;

% Compute components from ploop
im1 = double(imread('ploop.png'));
A1 = im2col(im1, [N N], 'distinct');
[PC1, ~] = svd(A1, 'econ');

% Reconstruct a natural image using ploop's components
im2 = double(imread('middlebury.png'));
A2 = im2col(im2, [N N], 'distinct');

Arec = PC1(:,1:M) * (PC1(:,1:M)' * A2);
imrec = col2im(Arec, [N N], size(im2), 'distinct');

% Compare with reconstruction using the natural image's own components
[PC2, ~] = svd(A2, 'econ');
ArecOwn = PC2(:,1:M) * (PC2(:,1:M)' * A2);
imrecOwn = col2im(ArecOwn, [N N], size(im2), 'distinct');

figure(20);
clf;
colormap('gray');

subplot(1,3,1);
imagesc(im2, [0 255]); axis image off;
title('Original');

subplot(1,3,2);
imagesc(imrec, [0 255]); axis image off;
title('6 components from ploop');

subplot(1,3,3);
imagesc(imrecOwn, [0 255]); axis image off;
title('6 components from middlebury');
%{
Q: Is the reconstruction reasonably good? Explain why.

Answer: Yes, the reconstruction is reasonably good and looks similar
to the one using middlebury's own components. Ploop's components
describe local brightness changes in different directions, which
also occur in natural image blocks. The main shapes are preserved,
although fine details are blurred.
%}

im = rand(512,512);
N = 8;

A = im2col(im, [N N], 'distinct');
[PC, S] = svd(A, 'econ');
PM = diag(S);

% Display the random image
figure(21);
clf;
imagesc(im);
colormap('gray');
axis image off;
title('Random image');

% Plot singular values and their logarithms
figure(22);
clf;

subplot(2,1,1);
plot(PM, 'o');
ylabel('Singular value');

subplot(2,1,2);
plot(log(PM), 'o');
ylabel('Log of singular value');
xlabel('Component number');

% Display the six largest principal components
figure(23);
clf;

for k = 1:6
    subplot(2,3,k);
    mesh(reshape(PC(:,k), N, N));
    title(sprintf('Principal component %d', k));
end
%{
Q: Do they appear as your answer to preparatory exercise 7?

Answer:
%}

N = 8;
M = 6;

% Compute components from random noise
imNoise = rand(512,512);
Anoise = im2col(imNoise, [N N], 'distinct');
[PCnoise, ~] = svd(Anoise, 'econ');

% Reconstruct middlebury using the noise components
imNatural = double(imread('middlebury.png'));
Anatural = im2col(imNatural, [N N], 'distinct');

Arec = PCnoise(:,1:M) * (PCnoise(:,1:M)' * Anatural);
imrecNoise = col2im(Arec, [N N], size(imNatural), 'distinct');

% Compare with middlebury's own components
[PCnatural, ~] = svd(Anatural, 'econ');
Arec = PCnatural(:,1:M) * (PCnatural(:,1:M)' * Anatural);
imrecNatural = col2im(Arec, [N N], size(imNatural), 'distinct');

figure(24);
clf;
colormap('gray');

subplot(1,3,1);
imagesc(imNatural, [0 255]); axis image off;
title('Original');

subplot(1,3,2);
imagesc(imrecNoise, [0 255]); axis image off;
title('6 components from noise');

subplot(1,3,3);
imagesc(imrecNatural, [0 255]); axis image off;
title('6 components from middlebury');
%{
Q: What is the result?

Answer:
%}

N = 8;
M = 6;

% Compute components from a natural image
imNatural = double(imread('middlebury.png'));
Anatural = im2col(imNatural, [N N], 'distinct');
[PCnatural, ~] = svd(Anatural, 'econ');

% Reconstruct noise using the natural image's components
imNoise = rand(512,512);
Anoise = im2col(imNoise, [N N], 'distinct');

Arec = PCnatural(:,1:M) * (PCnatural(:,1:M)' * Anoise);
imrec = col2im(Arec, [N N], size(imNoise), 'distinct');

figure(25);
clf;
colormap('gray');

subplot(1,2,1);
imagesc(imNoise, [0 1]); axis image off;
title('Original noise');

subplot(1,2,2);
imagesc(imrec, [0 1]); axis image off;
title('6 components from middlebury');
%{
Q: What is the result? How is it different compared to the
original noise image?

Answer: The reconstructed noise looks blurry and has less contrast.
The six components mainly describe smooth brightness changes, so
much of the rapid pixel-to-pixel variation in the noise is lost.
%}

%% Figure titles: corresponding lab questions
% Page numbers refer to lab-e-guide.pdf.
% The four-natural-image comparison still needs three additional images.

figure(1);
set(gcf, 'Name', 'Section 2, page 6: How many components are significant before mean subtraction?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 6'; 'How many components are significant before mean subtraction?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(2);
set(gcf, 'Name', 'Section 2, page 6: Which M leaves only small differences between remaining singular values?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 6'; 'Which M leaves only small differences between remaining singular values?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(3);
set(gcf, 'Name', 'Section 2, page 7: What are the statistical properties along the first two components?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 7'; 'What are the statistical properties along the first two components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(4);
set(gcf, 'Name', 'Section 2, pages 7-8: How does mean subtraction change the significant components?', 'NumberTitle', 'on');
sgtitle({'Section 2, pages 7-8'; 'How does mean subtraction change the significant components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(5);
set(gcf, 'Name', 'Section 2, pages 7-8: How many centred components are significant? Inspect their spread.', 'NumberTitle', 'on');
sgtitle({'Section 2, pages 7-8'; 'How many centred components are significant? Inspect their spread.'}, 'Interpreter', 'none', 'FontSize', 11);

figure(6);
set(gcf, 'Name', 'Section 2, pages 7-8: How many centred components are needed to reduce reconstruction error?', 'NumberTitle', 'on');
sgtitle({'Section 2, pages 7-8'; 'How many centred components are needed to reduce reconstruction error?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(7);
set(gcf, 'Name', 'Section 2, page 8: How would you describe the signal distribution?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 8'; 'How would you describe the signal distribution?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(8);
set(gcf, 'Name', 'Section 2, page 8: Can imagesc show the same distribution as the 3D PCA projection?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 8'; 'Can imagesc show the same distribution as the 3D PCA projection?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(9);
set(gcf, 'Name', 'Section 2, page 8: Can mesh show the same distribution as the 3D PCA projection?', 'NumberTitle', 'on');
sgtitle({'Section 2, page 8'; 'Can mesh show the same distribution as the 3D PCA projection?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(10);
set(gcf, 'Name', 'Section 3, pages 9-10: Original middlebury image: reference for reconstruction quality', 'NumberTitle', 'on');
sgtitle({'Section 3, pages 9-10'; 'Original middlebury image: reference for reconstruction quality'}, 'Interpreter', 'none', 'FontSize', 11);

figure(11);
set(gcf, 'Name', 'Section 3, pages 9-10: How is image energy distributed among the components?', 'NumberTitle', 'on');
sgtitle({'Section 3, pages 9-10'; 'How is image energy distributed among the components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(12);
set(gcf, 'Name', 'Section 3, page 10: How many components are sufficient, and where is detail lost? (middlebury only)', 'NumberTitle', 'on');
sgtitle({'Section 3, page 10'; 'How many components are sufficient, and where is detail lost? (middlebury only)'}, 'Interpreter', 'none', 'FontSize', 11);

figure(13);
set(gcf, 'Name', 'Section 3, page 10: How many components make the text readable?', 'NumberTitle', 'on');
sgtitle({'Section 3, page 10'; 'How many components make the text readable?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(14);
set(gcf, 'Name', 'Section 3.1, pages 10-11: Can you characterise the principal components?', 'NumberTitle', 'on');
sgtitle({'Section 3.1, pages 10-11'; 'Can you characterise the principal components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(15);
set(gcf, 'Name', 'Section 3.1, page 11: Does using components from another natural image change quality?', 'NumberTitle', 'on');
sgtitle({'Section 3.1, page 11'; 'Does using components from another natural image change quality?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(16);
set(gcf, 'Name', 'Section 3.2, page 11: What changes when the block size changes?', 'NumberTitle', 'on');
sgtitle({'Section 3.2, page 11'; 'What changes when the block size changes?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(17);
set(gcf, 'Name', 'Section 3.2, page 11: How many 16 x 16 components match 8 x 8 blocks with 6 components?', 'NumberTitle', 'on');
sgtitle({'Section 3.2, page 11'; 'How many 16 x 16 components match 8 x 8 blocks with 6 components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(18);
set(gcf, 'Name', 'Section 3.3, page 12: How do ploop principal values differ from natural-image values?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'How do ploop principal values differ from natural-image values?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(19);
set(gcf, 'Name', 'Section 3.3, page 12: How do ploop components differ from natural-image components?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'How do ploop components differ from natural-image components?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(20);
set(gcf, 'Name', 'Section 3.3, page 12: Is a natural image reconstructed using ploop components reasonably good?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'Is a natural image reconstructed using ploop components reasonably good?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(21);
set(gcf, 'Name', 'Section 3.3, page 12: Random image: reference for the comparison with preparatory question 7', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'Random image: reference for the comparison with preparatory question 7'}, 'Interpreter', 'none', 'FontSize', 11);

figure(22);
set(gcf, 'Name', 'Section 3.3, page 12: Do the random-image principal values agree with preparatory question 7?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'Do the random-image principal values agree with preparatory question 7?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(23);
set(gcf, 'Name', 'Section 3.3, page 12: Do the random-image components agree with preparatory question 7?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'Do the random-image components agree with preparatory question 7?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(24);
set(gcf, 'Name', 'Section 3.3, page 12: What happens when noise components reconstruct a natural image?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 12'; 'What happens when noise components reconstruct a natural image?'}, 'Interpreter', 'none', 'FontSize', 11);

figure(25);
set(gcf, 'Name', 'Section 3.3, page 13: How does noise reconstructed using natural-image components differ?', 'NumberTitle', 'on');
sgtitle({'Section 3.3, page 13'; 'How does noise reconstructed using natural-image components differ?'}, 'Interpreter', 'none', 'FontSize', 11);

% Label the component coordinates in the distribution plots.
figure(3);
xlabel('PC1 coordinate'); ylabel('PC2 coordinate');

figure(5);
for pairIndex = 1:4
    subplot(4,1,pairIndex);
    xlabel(sprintf('PC%d coordinate', pairIndex));
    ylabel(sprintf('PC%d coordinate', pairIndex + 1));
end

figure(7);
xlabel('PC1 coordinate'); ylabel('PC2 coordinate'); zlabel('PC3 coordinate');

% Return to the first plot after adding all labels.
figure(1);


