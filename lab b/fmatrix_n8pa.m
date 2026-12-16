% Estimate the fundamental matrix using the normalized eight-point algorithm.
%
% y1, y2: 3xN matrices containing matching image points.
% Each column represents the same physical point in the two images.
% Points must be written as [u; v; 1], with at least eight matching pairs.
%
% F: 3x3 fundamental matrix. Ideally, matching points satisfy:
% y2(:,k)' * F * y1(:,k) = 0.
%
% Normalization centres and scales the coordinates to improve
% numerical stability.
%
% Per-Erik Forssen, Oct 2003

function F = fmatrix_n8pa(y1,y2)

% Count the number of matching point pairs.
N = size(y1,2);

%% Normalize the coordinates in image 1

% Calculate the average point position.
y1m = mean(y1,2);

% Subtract the average position from every point.
% Square and add the coordinate differences to obtain squared distances.
% l is the root-mean-square distance from the centre, divided by sqrt(2).
l = sqrt(1/2/N*sum(sum((y1-y1m*ones(1,N)).^2)));

% Construct a matrix that:
% 1. Moves the average point position to the origin.
% 2. Scales the points so their RMS distance from the origin is sqrt(2).
S1 = [1/l  0  -y1m(1)/l;
      0   1/l -y1m(2)/l;
      0    0         1];

%% Normalize the coordinates in image 2

% Calculate the average point position in the second image.
y2m = mean(y2,2);

% Calculate the corresponding distance scale.
l = sqrt(1/2/N*sum(sum((y2-y2m*ones(1,N)).^2)));

% Construct the centring and scaling matrix for image 2.
S2 = [1/l  0  -y2m(1)/l;
      0   1/l -y2m(2)/l;
      0    0         1];

%% Apply the normalization

y1t = S1*y1;
y2t = S2*y2;

% The last row remains equal to 1 because both transformation
% matrices have [0 0 1] as their last row.

%% Build the equations for the fundamental matrix

% F has nine entries, so each matching pair gives one equation
% involving nine unknowns. Store these equations as the rows of A.
A = zeros(N,9);

for k = 1:N

    % Form the products of coordinates needed to expand:
    % y2t(:,k)' * F * y1t(:,k) = 0.
    %
    % reshape stores these coefficients in one row, in the same
    % column-wise order used later to reshape the solution into F.
    A(k,:) = reshape(y2t(:,k)*y1t(:,k)',1,9);
end

%% Solve the equations using singular value decomposition

% SVD writes A = U*S*V'.
% S contains the singular values.
% The last column of V gives the unit-length vector f that
% minimizes norm(A*f).
[U S V] = svd(A);

% Display the singular values to inspect how clearly the solution
% is separated from other possible solutions.
% For exactly eight pairs, the ninth null direction is implicit
% and is not included in diag(S).
fprintf('Singular values of data matrix:\n');
diag(S)'

% Arrange the nine entries of the solution into a 3x3 matrix.
% At this stage, F relates the normalized image coordinates.
F = reshape(V(:,end),3,3);

%% Enforce the rank-two constraint

% A valid fundamental matrix must have rank two:
% two nonzero singular values and one zero singular value.
% Noise in the image points can make the estimated F have rank three.
[Uf Sf Vf] = svd(F);

% Set the smallest singular value to zero.
S0 = Sf;
S0(3,3) = 0;

% Rebuild the matrix using the modified singular values.
% This gives the closest matrix of rank at most two to the current F,
% measured using the Frobenius norm.
F0 = Uf*S0*Vf';

%% Return to the original image coordinates

% The points were transformed using:
% y1t = S1*y1 and y2t = S2*y2.
%
% Substituting these into y2t'*F0*y1t = 0 gives:
% y2'*(S2'*F0*S1)*y1 = 0.
%
% Therefore, this matrix relates the original image coordinates.
F = S2'*F0*S1;
