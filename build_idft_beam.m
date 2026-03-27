function u = build_idft_beam(n1, n2, q1, q2, N1, N2, O1, O2)
% BUILD_IDFT_BEAM  Construct 2-D oversampled IDFT beam u_{n1,n2}(q1,q2)
%   as defined in Equations (4)–(5) of the paper.
%
% The beam is formed as the Kronecker product of horizontal and vertical
% components, each being a DFT steering vector with a fractional offset
% determined by the rotation index q_i:
%
%   u'_{n1}(q1)[k] = exp(j*2*pi*k*(n1*O1+q1)/(O1*N1))
%   u''_{n2}(q2)[k] = exp(j*2*pi*k*(n2*O2+q2)/(O2*N2))
%   u_{n1,n2} = u'_{n1} ⊗ u''_{n2}   (Kronecker product)
%
% All indices are 0-based.
%
% Inputs
%   n1, n2  – beam indices  (0-based, 0 ≤ n1 ≤ N1-1, 0 ≤ n2 ≤ N2-1)
%   q1, q2  – rotation indices (0-based, 0 ≤ q1 ≤ O1-1, 0 ≤ q2 ≤ O2-1)
%   N1, N2  – number of antenna elements per dimension
%   O1, O2  – oversampling factors
%
% Output
%   u – normalised beam vector of length N1*N2

k1 = (0 : N1-1)';   % [N1 × 1]
k2 = (0 : N2-1)';   % [N2 × 1]

% Horizontal component (Eq. 5, i=1)
u1 = exp(1j * 2*pi * k1 * (n1*O1 + q1) / (O1*N1));   % [N1 × 1]

% Vertical component (Eq. 5, i=2)
u2 = exp(1j * 2*pi * k2 * (n2*O2 + q2) / (O2*N2));   % [N2 × 1]

% 2-D beam via Kronecker product (Eq. 4)
u = kron(u1, u2);       % [N1*N2 × 1]
u = u / norm(u);        % unit-norm normalisation
end
