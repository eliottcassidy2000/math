# Two independent rails count the near-ceiling inverse fibers

[Shannon's budgeted Pascal rails](https://github.com/eliottcassidy2000/abstract-structures/commit/b3cfc5ea7d0c8abdf0dd36437d99d662b4381fbd) restrict positive subtraction marks in a reverse Gilbreath cone to a pair of full outer rails and a short interior. The following counts *all* compatible top rows for every requested height near the endpoint ceiling. The half-deficit budget is a parameter; after fixing it, the exponent of the width is constant. No prime-height ceiling is assumed.

## Geometry and algorithm

For a nonnegative integer wall word of length n+1 let B_j(i) be its all-addition reverse Pascal array. Use j=0 for the wall and i=0,...,n-j. The reverse gate takes parents A at (j-1,i) and b at (j-1,i+1), giving A+b or A-b when A>=b. The latter is a genuine alternative only if b>0. Its half-deficit at a later cell (v,x) is b*C(v-j,i-x), interpreted as zero outside the binomial range. Therefore a mark on the left rail i=0 can reach only x=0, and a mark on the right rail i=n-j can reach only x=n-v. **No outer-rail mark influences the interior; the two outer rails do not influence one another before the apex.** Conversely, an interior mark may influence either rail, which is why we fix that ledger first.

1. Enumerate interior mark sets using only the sites with apex weight C(n-j,i)<=D. Every such site has depth from the apex ell=n-j<=D. There are O(D) sites: the first interior pair contributes O(D), and all other sites are on layers ell=O(sqrt(D)) and at distances O(log(2D)) from an edge. For the latter two bounds use C(ell,h)>=C(ell,2) and C(ell,h)>=C(2h,h)>=2^h when 2<=h<=ell/2. On each candidate set, walk in increasing j, compute each b exactly from previous marks, and reject an illegal mark or total price exceeding D. Call the accepted interior price c and let H be B with just those interior choices applied. Since a rail mark cannot influence an interior gate's parents (which may touch a rail only if the output itself is on that rail), this enumeration is independent of their later choices.
2. For each outer rail scan forward, storing counts indexed by d in [0,D-c], the total half-deficit from that rail's previous marks. Its current height is exactly the H-height minus 2d; there is a unique same-side path from any earlier rail mark. At each step addition retains d. For a legal positive subtraction increment d by the *actual* right parent b. That right parent is the fixed H-value on the left rail; on the right rail it is H minus 2d. The other parent is recovered by the same rule. Nothing else about the previous choices matters to the two transitions.
3. Combine the two count histograms, retaining pairs with c+d_left+d_right<=D. Apply the final apex gate to H_(n-1)(0)-2d_left and H_(n-1)(1)-2d_right. Its legal addition and positive subtraction generate the endpoint histogram, multiplying the two independent counts. In particular, a final subtraction must also fit the remaining budget.

A genuine positive mark changes a gate value. Different ledgers cannot generate the same top row because taking forward absolute differences recovers the entire cone from that row. This counts inverse completions, not choices of sign at zero. Width zero is just the singleton wall. Store predecessor counts if a witness or uniform draw of an inverse row is wanted.

Integer arithmetic complexity is 2^O(D) poly(n,D) operations; a literal implementation precomputes Pascal data quadratically in n, then spends O(nD+D^2) operations on the scans/merge for each ledger after applying its interior corrections (computable in O(nD+D²) for the needed rail parents and interior gates). The bit lengths are polynomial in n and the input bit lengths: heights are bounded by the all-addition ceiling, and count bit lengths by the number of gates. This replaces a search with width raised to an exponent depending on D. It says nothing about whether a given prime input meets the near-ceiling promise.

## Exact replay

The following finite replay compares full multiplicity histograms with literal reverse enumeration on 2,540 binary word and budget cases, including all widths through seven and D through four. Numbers for heights/binomials here are exact in the small replay; arbitrary widths use big integers as in the proof.

```js
function choose(a,b){
 if(b<0||b>a)return 0; let q=1;
 for(let i=1;i<=b;i++)q=q*(a-i+1)/i;
 return q;
}
function ceilings(w){
 const B=[w];
 while(B.at(-1).length>1){
  const a=B.at(-1);B.push(a.slice(1).map((v,i)=>v+a[i]));
 }
 return B;
}
function rails(w,D){
 const n=w.length-1;if(!n)return new Map([[w[0],1n]]);
 const B=ceilings(w), I=[], ans=new Map(), marks=[];
 for(let j=1;j<n;j++)for(let i=1;i<n-j;i++)
  if(choose(n-j,i)<=D)I.push([j,i]);
 const val=(j,i)=>B[j][i]-2*marks.reduce((v,[l,k,q])=>v+(l<=j?choose(j-l,k-i)*q:0),0);
 function finish(cost){
  const cap=D-cost;
  function states(side){
   let S=new Map([[0,1n]]);
   for(let j=1;j<n;j++){
    const i=side?n-j:0;
    const U=val(j-1,i),V=val(j-1,i+1);
    const T=new Map(S);
    for(const [d,m] of S){
     const a=U-2*(side?0:d), b=V-2*(side?d:0);
     if(a>=b&&b>0&&d+b<=cap)T.set(d+b,(T.get(d+b)??0n)+m);
    }
    S=T;
   }
   return S;
  }
  const LS=states(0), RS=states(1);
  for(const [l,lm] of LS)for(const [r,rm] of RS)if(l+r<=cap){
   const a=val(n-1,0)-2*l,b=val(n-1,1)-2*r;
   ans.set(a+b,(ans.get(a+b)??0n)+lm*rm);
   if(a>=b&&b>0&&l+r+b<=cap)ans.set(a-b,(ans.get(a-b)??0n)+lm*rm);
  }
 }
 function dfs(k,cost){
  if(k===I.length){finish(cost);return}
  const [j,i]=I[k], a=val(j-1,i), b=val(j-1,i+1);
  dfs(k+1,cost);
  const pay=b*choose(n-j,i);
  if(a>=b&&b>0&&cost+pay<=D){
   marks.push([j,i,b]);dfs(k+1,cost+pay);marks.pop();
  }
 }
 dfs(0,0);return ans;
}
function brute(w,D){
 const n=w.length-1, ans=new Map();
 function rec(a,j,i,b,d){
  if(i===a.length-1){
   if(b.length===1)ans.set(b[0],(ans.get(b[0])??0n)+1n);
   else rec(b,j+1,0,[],d);
   return;
  }
  const x=a[i],y=a[i+1],p=y*choose(n-j,i);
  rec(a,j,i+1,[...b,x+y],d);
  if(x>=y&&y>0&&d+p<=D)rec(a,j,i+1,[...b,x-y],d+p);
 }
 rec(w,1,0,[],0);return ans;
}
let tests=0;
for(let n=1;n<=7;n++)for(let m=0;m<(1<<(n+1));m++)for(let d=0;d<=4;d++){
 const b=Array.from({length:n+1},(_,i)=>(m>>i)&1);
 const a=rails(b,d), s=brute(b,d);
 if(a.size!==s.size||[...a].some(([x,m])=>s.get(x)!==m))throw Error([n,m,d]);
 tests++;
}
console.log(tests);
```
