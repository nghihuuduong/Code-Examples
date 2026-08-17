function updatePatch(obj, solutionArray)
%   This function updates the deformed configuration of the given Patch object

%   determine the control variable increment in homogenous coordinate system
coefs = reshape(solutionArray, 3, obj.patchDefAxis.number);

coefs = coefs.*repmat(obj.patchDefAxis.coefs(4, :), 3, 1);

%   udpate the deformed beam axis
obj.patchDefAxis.coefs(1:2, :) = obj.patchDefAxis.coefs(1:2, :) + coefs(1:2, :);

%   update the cross-sectional rotation
obj.patchRotation.coefs(1, :) = obj.patchRotation.coefs(1, :) + coefs(3, :);

%   determine the number of elements
numElem = obj.patchNumElem;

%   update the elements of the current patch
for i = 1:1:numElem
    obj.patchElemArray{i}.updateElem(obj.patchDefAxis, obj.patchRotation);
end

end

