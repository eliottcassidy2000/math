# The nine-flag Boolean audit sees the isolated column

The [nine-flag XOR audit](./project-zeros-nine-flag-fair-xor-two-error-frontier.md) needs three appended linear checks with every physical column, or four after any single puncture, even if fairness is not required. Allow arbitrary Boolean checks of the true row instead, still permitting two adversarial bit errors anywhere in the transmitted physical and check bits. The exact unqualified budget is **three** before and after every puncture. But with individually fair checks, the isolated column is different: delete it and the minimum becomes **four**. Deleting any of the nine cycle columns still permits three fair checks.

At target distance five, two physical rows at distance d must get check labels in {0,1}^r at mutual distance at least max(0,5−d). This is a small finite constraint system. Try colors for the least-flexible remaining row, restrict its neighbors' allowed colors by the appropriate Hamming ball complement, and backtrack. Fix the first row label to zero, since complementing any common check bit preserves both distances and fairness. The unrestricted two-check failure follows from the fair search only if fairness is disabled: this additional check is included below. For the fair version bound, separately for each check bit, the lowest and highest attainable number of ones among the currently permitted labels. Reject branches that cannot reach nine. This pruning is necessary (not assumed sufficient), and complete assignments explicitly check fairness.

For the isolated-column case the previously published fair four-XOR witness also gives a fair four-Boolean witness. All other witnesses are produced by the exact script. The eight-valued check labeling at the isolated puncture is still enough if fairness is dropped, so the obstruction is to fairness, not to the number of physical bits alone. In the nine-cycle picture it distinguishes the isolated column from every one of the other nine with a fault-tolerance statistic.

```js
const X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285];
const w=Uint8Array.from({length:1024},(_,x)=>x.toString(2).replaceAll("0","").length);
function color(j,r,fair=true){
 const m=j<0?1023:1023^(1<<j),C=X.map(x=>X.map(y=>Math.max(0,5-w[(x^y)&m]))), lim=1<<r;
 const D=Array.from({length:lim},(_,x)=>Array.from({length:5},(_,d)=>Array.from({length:lim},(_,y)=>y).reduce((s,y)=>s|(w[x^y]>=d?1<<y:0),0)));
 const F=Array(18).fill((1<<lim)-1),A=Array(18).fill(-1);
 function visit(left,F){
 if(!left)return !fair||Array.from({length:r},(_,j)=>A.filter(a=>a>>j&1).length).every(x=>x===9)?A.slice():null;let i=-1,b=Infinity;for(let k=0;k<18;k++)if(left>>k&1){const q=w[F[k]];if(q<b){i=k;b=q;}}
 if(!b)return null; if(fair)for(let j=0;j<r;j++){let lo=0,hi=0;for(let i=0;i<18;i++){let f=left>>i&1?F[i]:1<<A[i];const mask=Array.from({length:lim},(_,k)=>k).reduce((s,k)=>s|((k>>j&1)<<k),0);if(f&mask)hi++;if(!(f&~mask))lo++;}if(lo>9||hi<9)return null;}
 for(let v=0;v<lim;v++)if(F[i]>>v&1){
 A[i]=v;const E=F.map((x,k)=> x&D[v][C[i][k]]);const a=visit(left^(1<<i),E);if(a)return a;
 }return null;
 }
 F[0]=1;return visit((1<<18)-1,F);
}
for(let j=-1;j<10;j++){
 if(color(j,2,false)||!!color(j,3)!==(j!==0))throw Error(j);
}
const iso=[0,3,3,3,4,7,4,1,2,6,5,5,7,3,2,5,0,0];
if(X.some((x,i)=>X.slice(i+1).some((y,k)=>w[(x^y)&1022]+w[iso[i]^iso[i+k+1]]<5)))throw Error("unrestricted witness");

```
