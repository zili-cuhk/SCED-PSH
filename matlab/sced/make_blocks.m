function blocks = make_blocks(p, block_size)
%MAKE_BLOCKS  Consecutive index blocks {1:b, b+1:2b, ...} covering 1:p.
nb = ceil(p / block_size);
blocks = cell(nb, 1);
for k = 1:nb
    blocks{k} = ((k - 1) * block_size + 1 : min(k * block_size, p))';
end
end
