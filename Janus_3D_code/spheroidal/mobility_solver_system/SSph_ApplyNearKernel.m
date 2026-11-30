function out = SSph_ApplyNearKernel(Xtrg,Xsrc,par,density)
% Optional memory-bounded TSL kernel subtraction; same kernel and sums.
% direct_kernel_chunk_rows counts interleaved target DOFs, not points.
% Default (absent/zero) preserves the original full-matrix calculation.
rows=0;
if isfield(par,'direct_kernel_chunk_rows'), rows=par.direct_kernel_chunk_rows; end
if rows==0 || ~strcmp(par.flag_pot,'TSL_Stk_3D')
    out=Kernel_Eval(Xtrg,Xsrc,par)*density;
    return;
end
validateattributes(rows,{'numeric'},{'scalar','integer','positive'});
assert(~strcmp(par.keval,'ind'),'Chunked kernel requires explicit coordinates.');
out=zeros(size(Xtrg,1),size(density,2),'like',density);
for first=1:rows:size(Xtrg,1)
    idx=first:min(first+rows-1,size(Xtrg,1));
    chunk=par;
    chunk.ci=par.ci(idx);
    chunk.nor=par.nor(idx,:);
    out(idx,:)=Kernel_Eval(Xtrg(idx,:),Xsrc,chunk)*density;
end
end
