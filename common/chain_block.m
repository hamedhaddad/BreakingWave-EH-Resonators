function b = chain_block(a, bb, c, rho, zc)
%CHAIN_BLOCK  Rigid block [mass, rotary inertia about centroid, centroid
%offset beyond the plate tip]; edges a (x), bb (y), c (plate axis).
m = rho * a * bb * c;
b = [m, m * (a^2 + c^2) / 12, zc];
end
