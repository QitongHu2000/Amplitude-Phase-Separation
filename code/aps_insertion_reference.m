function [discrete,continuous] = aps_insertion_reference(A1,A2,t,M,Nm,Nt)
% Small dense controls for Figs. 2 and 3. These do not simulate a clock.
% The block column stores the orders with the factor (-i)^k included.
    d = size(A1,1);
    S = diag(ones(M,1),-1);
    Id = eye(M+1);
    h = t/(Nt*Nm);
    D = expm(-h*A1);
    % One off-diagonal update per grid cell. The endpoint on the left
    % receives its positive-time dissipative factor after the insertion.
    step = kron(Id,D) + kron(S,(-1i*h)*(D*A2));
    readout = kron(ones(1,M+1),eye(d));
    input = kron(Id(:,1),eye(d));
    discrete = (readout*(step^Nm)*input)^Nt;
    if nargout>1
        generator = kron(Id,-A1)+kron(S,-1i*A2);
        continuous = (readout*expm((t/Nt)*generator)*input)^Nt;
    end
end
