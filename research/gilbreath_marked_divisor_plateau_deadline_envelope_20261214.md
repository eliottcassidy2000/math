# A marked-divisor deadline envelope for all bounded Gilbreath source heights

On the first **1,048,576 actual half-gaps**, through prime 16,290,089, no raw source of height at most **12** feeds any orange cell of the prime-3 wall. The certificate reads at most 87 shallow rows, independent of what any larger source does. In the first 262,144 half-gaps it reads 77 rows; the same calculation bounds any interior orange descendant of a raw source ≤12 by depth 82. These are finite statements, not a uniform shallow-row theorem.

## Plateau and exit rule

Follow any larger-parent route forward from an actual raw gap. Its height remains the same during zero tolls and strictly decreases at a nonzero toll. Give height h a marked run in row t if all entries of that maximal run are divisible by h and at least one entry is **exactly** h. A zero-toll plateau beginning at row t at height h forces its whole used row-t support to lie in one such run. This is the signed endpoint inversion: adding a new extreme value preserves zero sibling residue only if the extreme value is itself divisible by h.

Suppose the next nonzero toll is v, leaving orange height h−v≥2. Immediately before paying it, the old support is still inside the marked run. The skipped sibling has a single new extreme row-t entry u plus terms from the old support, so v≡±u mod h. Because 0<v<h, the new endpoint must lie **outside the maximal divisible run**, immediately beside it. Thus an eligible row-t run of length L, with exterior residue ±v, permits an entry to height h−v only by row t+L. This rule keeps an exact height mark and the identity of the outside residue. Pure run gcds would count constant-zero stretches as if they contained a source.

If instead no further toll is paid and the route ends precisely at the wall, the used row-t interval is an initial prefix. Hence an orange wall arrival has depth ≤t+L₀−1 for an actual marked **initial** run of length L₀. Replacing L₀ by the longest marked run anywhere gives a bound on interior ancestry as well.

## Deadline sweep and replay

At row 1 record actual first births from each allowed raw cap G separately: adjacent gaps g,g' give a candidate h=|g−g'|≥2 just when max(g,g')≤G. The first toll is positive, so the raw cap is never retained beyond the top row. For each height keep the maximum possible **entry deadline**, allowing all earlier entries as an overestimate. Run the transition rule down the rows in increasing depth, updating lower-height deadlines. When no further entry is within deadline, later *new* arrivals are impossible; the longest-run or initial-run check has already allowed all possible zero suffixes. This is an outer envelope, not a claim that independently admitted transitions compose.

For input length 2^20 and caps G=5,…,12, the last scanned entry depths are 26,34,34,60,67,67,80,87. No one of these caps ever has an eligible marked initial run. For input length 2^18, the interior upper bounds for the same caps are 40,43,43,54,68,68,78,82. Counts include shallow eligibility scans; they are not asserted optimal.

```js
function tiers(N=262144,Gmax=12){
 const LIM=Math.ceil(1.1*(N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))));
 const a=new Uint8Array((LIM>>>1)+1);for(let p=3;p*p<=LIM;p+=2)if(!a[p>>>1])for(let j=p*p;j<=LIM;j+=2*p)a[j>>>1]=1;
 const g=new Uint16Array(N);let prev=3,at=0;
 for(let p=5;p<=LIM&&at<N;p+=2)if(!a[p>>>1]){g[at++]=(p-prev)/2;prev=p;}
 if(at!==N)throw Error("inventory");
 let U=Array.from({length:Gmax+1},()=>new Int32Array(Gmax+1));
 let L=new Int32Array(Gmax+1),depth=new Int32Array(Gmax+1), interior=new Int32Array(Gmax+1);
 for(let i=0;i+1<N;i++){let G=Math.max(g[i],g[i+1]),h=Math.abs(g[i]-g[i+1]);if(G>Gmax||h<2)continue;for(let q=G;q<=Gmax;q++)U[q][h]=1;}
 let t=0, n=N, x=g.slice();
 for(t=1;t<N;t++){
    if(!U.some(row=>row.some(deadline=>deadline>=t)))break;
    for(let i=0;i+1<n;i++)x[i]=Math.abs(x[i+1]-x[i]);n--;
    let done=true;
    for(let h=2;h<=Gmax;h++){
       let req=false;for(let q=h+1;q<=Gmax;q++)if(U[q][h]>=t){req=true;depth[q]=t;}
       if(!req)continue;
       done=false;
       let run=0,flag=false,hit=new Int32Array(h),prefix=0, longest=0;
       function add(i){if(i<0||i>=n)return;const k=x[i]%h;if(k){hit[k]=Math.max(hit[k],run);hit[h-k]=Math.max(hit[h-k],run);}}
       for(let j=0;j<=n;j++){
         if(j<n&&x[j]%h===0){run++;flag||=x[j]===h;continue;}
         if(flag){longest=Math.max(longest,run);if(j===run)prefix=j; add(j-run-1);add(j);}
         run=0;flag=false;
       }
       for(let q=h+1;q<=Gmax;q++)if(U[q][h]>=t){
         if(longest)interior[q]=Math.max(interior[q],t+longest-1);
         if(prefix)L[q]=Math.max(L[q],t+prefix-1);
         for(let loss=1;loss<=h-2;loss++)if(hit[loss])U[q][h-loss]=Math.max(U[q][h-loss],t+hit[loss]);
       }
    }
    if(done)break;
 }
 const max=L.reduce((a,b)=>Math.max(a,b),0);let p=g.slice(0,max+1);for(let i=0;i<=max;i++){if(p[0]>1)throw Error("early wall "+i);p=p.slice(1).map((v,j)=>Math.abs(v-p[j]));}
 return {N,Gmax,lastPrime:prev,totalRows:t-1,maxWall:[...L],depth:[...depth],interior:[...interior]};
}
console.log(tiers(262144,12));
console.log(tiers(1048576,12));
```

This absorbs [Hardy's two-unit gate](https://github.com/eliottcassidy2000/math/blob/e7b8e2b5fa4951260f4d2d7339da3ac70227bcb6/research/hardy_gilbreath_two_unit_loss_mod_six_and_row_one_20261214.md) into a finite envelope that allows any admissible loss budget between a raw seed and its wall height. Archive comparisons: the [unimodular route gcd](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-unimodular-toll-route-gcd.md) retains integer divisibility, the [fixed-support Schur staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/schur-packing-defect-finite-staircase-period-three.md) suggests an upper envelope rather than enumerating every history, and [prime-rib shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-rib-stacking-bipartite-toll-matching.md) distinguish a continuation's exterior endpoint from an unmarked run. Uniform bounds for moving marked runs, and the unrestricted initial gap heights, remain open.
