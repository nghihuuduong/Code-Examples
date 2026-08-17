function setElemConnectArray(obj)
%   This function sets the connectivity array of the given Element object

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   determine the index of non-vanishing basis functions over the element
basisIndex = nrbnumbasisfun(0.5*(rangeParaVar(1) + rangeParaVar(2)), obj.elemIniAxis) + 1;

%   determine the element connectivity array
for i = 1:1:numel(basisIndex)
    for j = 1:1:3
        index = 3*(basisIndex(i) - 1) + j;
        
        obj.elemConnectArray = cat(2, obj.elemConnectArray, index);
    end
end

end

