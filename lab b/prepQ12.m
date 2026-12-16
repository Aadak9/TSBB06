%% Linear Triangulation
function xb = prepQ12(y1, y2, C1, C2)
    % Reconstruct a 3D point from its positions in two images.
    % y1, y2: homogeneous image points, each a 3x1 vector.
    % C1, C2: camera matrices, each a 3x4 matrix.

    % Create matrices for computing cross products with the image points.
    y1_tri = liu_crossop(y1);
    y2_tri = liu_crossop(y2);

    % The projected 3D point must be parallel to the observed image point.
    % Their cross product should therefore be zero.
    % Stack the equations from both cameras into A*xb = 0.
    A = [y1_tri * C1;
         y2_tri * C2];

    % Use SVD to solve the equations.
    [~, ~, V] = svd(A);

    % The last column of V gives the homogeneous 3D point that
    % minimizes norm(A*xb), subject to norm(xb) = 1.
    xb = V(:, end);

    % Divide by the last coordinate to obtain xb = [X; Y; Z; 1].
    % This assumes the reconstructed point is finite.
    xb = xb / xb(4);
end

    