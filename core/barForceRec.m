%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: October 19, 2025                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% This function calculates internal force in each bar element of the truss 
% system and assembles into the global internal force vector.
%
% Inputs:
% -------
% coords (array): nodal coordinates in the current iteration (nNodes, 2)
% coordsPrev (array): nodal coornidates in the previous iteration (nNodes, 2)
% E (float): Modulus of elasticity of the bar element
% A (float): Cross-sectional area of the bar element
% L (float): Current length of the bar element
% L0 (float): Original length of the bar element
% theta (float): angle of the bar (radian) wrt global coordinate system
% intF (array): Internal force vector of the bar element (2 * nDof, 1)
% map (array): Mapping of the DOFs of current bar element wrt system (4, 1)
% reshapeIdx (array): order of indices required to reshape structure's 
%                     dofs (nDof, 1)
% barF (float): Value of axial force in the bar element in current iteration
%
% Outputs:
% --------
% axialForce (float): Axial force of the bar element in current iteration
% intF (array): Internal force vector of the bar element in current 
%               iteration (2 * nDof, 1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [axialForce, intF] = barForceRec(coords, coordsPrev, E, A, L, L0, ...
                                          theta, intF, map, reshapeIdx, barF)
    % Legacy incremental projection recovery.  Retained for reference.
    % dU = reshape((coords - coordsPrev)', [], 1);
    % T = transformationMatrix(theta);
    % dULocal = T * dU(ismember(reshapeIdx, map), 1);
    % natDef = [-1, 0, 1, 0] * dULocal;
    % axialForce = E * A / L0 * natDef;
    % kLocal = barStiffness(E, A, L);
    % kGeom = geomStiffness(barF, L);
    % fLocal = (kLocal + kGeom) * dULocal;
    % intF(map, 1) = intF(map, 1) + T.' * fLocal;

    % Exact corotational force recovery.  This function returns increments,
    % because the solvers accumulate both axialForce and intF across Newton
    % iterations.  Evaluate the element force at the current and previous
    % configurations, then return their difference in global coordinates.
    coordVector = reshape(coords.', [], 1);
    coordPrevVector = reshape(coordsPrev.', [], 1);
    [isMapped, localIdx] = ismember(map, reshapeIdx);
    if ~all(isMapped)
        error('Bar DOF map is inconsistent with reshapeIdx.');
    end

    x = coordVector(localIdx);
    xPrev = coordPrevVector(localIdx);
    chord = x(3:4) - x(1:2);
    chordPrev = xPrev(3:4) - xPrev(1:2);
    currentLength = norm(chord);
    previousLength = norm(chordPrev);
    if currentLength <= eps || previousLength <= eps
        error('Bar length must remain positive during force recovery.');
    end

    direction = chord / currentLength;
    directionPrev = chordPrev / previousLength;
    currentForce = E * A / L0 * (currentLength - L0);
    currentNodalForce = currentForce * [-direction; direction];
    previousNodalForce = barF * [-directionPrev; directionPrev];

    axialForce = currentForce - barF;
    intF(map, 1) = intF(map, 1) + currentNodalForce - previousNodalForce;
end
