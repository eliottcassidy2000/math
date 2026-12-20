# Every globally minimum period-240 Brier cover uses the same primes

[Shannon's exact 17-guard exclusion](./shannon-brier240-global-eighteen-guard-optimum.md) leaves 72 normalized residual boards after pruning with the relaxed budget 18. Running the same search at budget 18 makes 24 of these feasible. Every feasible board uses all four pure dyadic primes and all four large presplit mixed primes. In every feasible board, each of the ten shorter residual primes is compulsory. The three remaining primes 4278255361, 394783681 and 46908728641 are the only individually omissible ones; since the three together are absent in the known 18-guard witness, the minimum inventory is **globally unique**. This does not claim uniqueness of phase placement or extension to other periods.

## Exact modifications to the published replay

In the residual-board generator, add a fifth argument `used` to `large(j,L,S,norm5)`. Initialize it to `[]`, pass it unchanged down the skip branch, and append `mix[k].p` in the branch that uses guard `k`. Replace `res.push({L,S})` by `res.push({L,S,ps:g.ps,used})`. These additions preserve exactly the same 72 boards; they retain the names of the fixed primes.

Initialize `win=[]` alongside the original final-search variables. Replace the last three lines of the final search (the budget-17 check and final assertions) by the following code. The single-guard omission calls keep budget 18, not 17, and the existing failure memo can be reused because its key already includes both remaining guard set and budget.

```js
 let f=(1<<opts.length)-1;
 if(go(full,f,c.S)){
   let able=[];
   for(let i=0;i<opts.length;i++)
     if(go(full,f^(1<<i),c.S)) able.push(bank[i].p);
   win.push({pure:c.ps.map(x=>x[0]),large:c.used,able});
 }
}
assert(win.length===24 && calls===2743656);
for(const z of win){
 assert(z.pure.join()==="3,5,17,257");
 assert(z.large.join()==="7,11,31,331");
 assert(z.able.join()==="4278255361,394783681,46908728641");
}
```

These checks were run with the original factorization/order verifier and the entire affine/residual normalization. In the pure normalization, equal-union/equal-cost deduplication does not obscure labels: all winning representative pure sets have size four, which already commits every pure prime in this inventory. Affine maps and CRT translations used by the search preserve the prime labels. Finally, each of the 18 compulsory labels occurs in every feasible placement, and a valid 18-label placement exists, proving uniqueness.
