# Four is the first nondegenerate additive XOR arity for the binding word

The [two-summand obstruction](https://github.com/eliottcassidy2000/math/blob/f8e3efea81b1aeba36e76a137a2c943fee811a4b/research/collatz-binding-word-additive-carry-obstruction.md) and its [physical factor audit](https://github.com/eliottcassidy2000/math/blob/01387382eb2d6f05a8de055740bdb89dcabb01e2/research/collatz-binding-additive-split-exact-factorable-radius.md) concern the fixed product R=287593994427270674814 of word 76234. Here every summand must be positive, the ordinary sum must be R, and the table words must XOR to the target. Nondegenerate means the summand words are linearly independent over F₂. This makes the summands and target a circuit.

- Every three-summand solution, with **no grid radius or factorability condition at all**, is, up to order, P,Q,R−P−Q with P,Q≥1 and P+Q≤693. Its words are (0,0,76234). The least relaxed radius for this degenerate family is N−346, attained with P,Q=346,347.
- Four summands suffice **inside the physical square** and within the original grid radius. The exact relaxed minimum radius for a rank-four split is **18893311945031248**. The physical witness below gives radius **18893311945432112**, only 400864 above the relaxed lower bound. The physical optimum between these bounds is not asserted.

## Proof mechanism

For any table modulus m, the discrepancy between ordinary addition and XOR is the parity of the total carry floor(sum of reduced summand residues / m). For three summands the carry is zero or two. At carry zero each residue is at most R mod m; at carry two every residue exceeds R mod m because the other two sum to at most 2(m−1). In particular the problem is not the binary no-carry decision applied blindly to both edges of a parenthesization.

For the exact classification, split all [1,R−1] at the table-floor boundaries. In each interval the full word is constant. For ordered interval names I≤J≤K, the third word is forced; feasibility is exactly R in the interval [sum of lower endpoints, sum of upper endpoints]. The possible sums of three integer intervals fill that whole interval. There are 1,497 intervals and only one valid unordered interval triple: the first interval twice (word zero), and [R−693,R−1] once (word 76234). This is why any extra positive third part still fails to create a new independent word, even if allowed anywhere in the square.

For four, in any candidate the target's twin bits at table indices (8,18) and (9,19) each differ. Consequently some summand must split each twin; enumerate those two distinguished intervals, or, if they coincide, one interval splitting both. With a radius d≤D/2, where D=floor(N/4)−206 is the original radius, the center-phase sum must be 1903: all more distant sums are excluded just by |R−kN|≤4d, and the neighboring center sums 1902 and 1904 already fail. Enforce this phase sum on the remaining grid intervals, take the XOR of all four full words, test rank four, then use the same interval sum criterion. The replay produces a witness at the stated bound and no witness one unit below it. Relaxing radius is monotone, so that is exact for integers.

At the relaxed minimum the four grid phases are 1548, 177, 17, 161, with signed offsets (−396,−57,−18893311945031248,−18893311945031248). In this example eighteen of the twenty moduli have carry two. Allowing these even carries is essential; the constituent positive words are not obtained by composing carry-free binary splits.

## Physical certificate

Each line gives two legal factors in [1, 17,917,453,517] and its full word.
```
1137052720 × 17147751889  :  181297
3306103636 × 16183963154  :  387194
2464524347 × 14956578396  :  736975
13363898434 × 13299217017  :  867150
```
Their products sum to R, their words XOR to 76234, and the four words are independent. The phases are 129, 354, 244, 1176. This is a physical additive circuit, not a claim that the original XOR triangle can be realized by addition, that these products repair the separate 24-read bank, or that there is a Collatz descent.

The distinction between a parity solution and the surviving integer interval is the [bounded integer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) mechanism. Here both phase and sign of the carry matter. Literal row/column contacts were not imposed on the four-factor witness.

## Exact replay

```js

const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const M=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);M.push(...M.map(x=>x+12n));
const R=287593994427270674814n,D=N/4n-206n;
const word=p=>M.reduce((z,m,i)=>z|(Number((p/m)&1n)<<i),0),wr=word(R);
const mn=(x,y)=>x<y?x:y,mx=(x,y)=>x>y?x:y;
function menu(d,kmax=1903){
 const G=[];if(2n*d>=N){for(let lo=mx(1n,N-d);lo<R;){const hi=M.reduce((r,m)=>mn(r,(lo/m+1n)*m-1n),R-1n);G.push([lo,hi,word(lo),0]);lo=hi+1n;}return G;}for(let k=1;k<=kmax;k++){
 const mid=BigInt(k)*N,L=mid-d,H=mn(mid+d,R);
 for(let lo=L;lo<=H;){
 const hi=M.reduce((r,m)=>mn(r,(lo/m+1n)*m-1n),H);
 G.push([lo,hi,word(lo),k]);lo=hi+1n;}
 }
 return G;
}
function run(d,req=true){
 const G=menu(d), W=new Map();for(const x of G){const k=x[2];if(!W.has(k))W.set(k,[]);W.get(k).push(x);}
 let count=0,witness=null;
 for(let i=0;i<G.length;i++)for(let j=i;j<G.length;j++){
  const p=G[i],q=G[j];if(p[0]+q[0]+q[0]>R)break;
  const z=wr^p[2]^q[2];
  if(req&&(new Set([z,wr,p[2],q[2]]).size!==4||[z,wr,p[2],q[2]].includes(0)))continue;
  const L=R-p[1]-q[1],H=R-p[0]-q[0];
  if(!W.has(z))continue;
  for(const t of W.get(z)){if(t[0]<q[0]||t[1]<L)continue;if(t[0]>H)break;
   if(t[1]>=L){count++;if(!witness){const tt=mx(L,t[0]),pp=mx(p[0],R-tt-q[1]),qq=R-tt-pp;witness=[pp,qq,tt].map(String);} }
  }
 }
 return {N:String(N),D:String(D),d:String(d),G:G.length,count,witness};
}

function four(d){
 if(d>N/3n)throw Error("phase assumptions");
 const G=menu(d), by=[];
 for(const x of G)(by[x[3]]??=[]).push(x);
 const forceA=G.filter(x=>((x[2]>>7)^(x[2]>>17))&1), forceB=G.filter(x=>((x[2]>>8)^(x[2]>>18))&1);
 const both=G.filter(x=>((((x[2]>>7)^(x[2]>>17))&1)&&(((x[2]>>8)^(x[2]>>18))&1)));
 const ok=(A,B,C,F)=>{
 const w=[A[2],B[2],C[2],F[2]];
 if(w.reduce((s,x)=>s^x)!==wr)return null;
 const lo=A[0]+B[0]+C[0]+F[0],hi=A[1]+B[1]+C[1]+F[1];if(lo>R||hi<R)return null;
 const X=new Set([0]);for(const t of w){if(X.has(t))return null;for(const e of [...X])X.add(e^t);}
 for(let j=0;j<4;j++)for(let k=0;k<j;k++)if(w[j]===w[k])throw Error("rank");
 let slack=R-lo;const ps=[A,B,C,F].map(x=>{const z=mn(slack,x[1]-x[0]);slack-=z;return x[0]+z;});
 if(slack!==0n||ps.reduce((x,y)=>x+y)!==R||ps.map(word).reduce((x,y)=>x^y)!==wr)throw Error("witness");
 return {d:String(d),ps:ps.map(String),w,ks:[A[3],B[3],C[3],F[3]],both:both.length,counts:[forceA.length,forceB.length]};
 };
 const totals=[1901,1902,1903,1904].filter(k=>{const x=BigInt(k)*N-R;return x>=-4n*d&&x<=4n*d});
 for(const T of totals){
 for(const A of forceA)for(const B of forceB){if(A===B)continue;const rem=T-A[3]-B[3];if(rem<2)continue;
 for(let j=1;2*j<=rem;j++)for(const C of by[j]??[])for(const F of by[rem-j]??[]){
 const p=ok(A,B,C,F);if(p)return p;
 }}
 for(const A of both)for(let x=1;3*x<=T-A[3];x++)for(let y=x;2*y<=T-A[3]-x;y++)
 for(const B of by[x]??[])for(const C of by[y]??[])for(const F of by[T-A[3]-x-y]??[]){
 const p=ok(A,B,C,F);if(p)return p;
 }
 }
 return null;
}
const T=run(N-1n,false),G=menu(N-1n);
const J=T.witness.map(p=>G.find(([l,h])=>l<=BigInt(p)&&BigInt(p)<=h));
if(T.count!==1||G.length!==1497||J[0]!==G[0]||J[1]!==G[0]||
   J[2][0]!==R-693n||J[2][1]!==R-1n||J[2][2]!==wr||
   run(N-347n,false).count!==0||run(N-346n,false).count!==1)throw Error("three");
const mind=18893311945031248n;
if(four(mind-1n)!==null||four(mind)===null)throw Error("four radius");
const F=[["1137052720","17147751889"],["3306103636","16183963154"],["2464524347","14956578396"],["13363898434","13299217017"]].map(p=>p.map(BigInt)), k=[129,354,244,1176].map(BigInt);
const P=F.map(([a,b])=>{if(a<1n||a>U||b<1n||b>U)throw Error("factor");return a*b;});
const dd=P.map((p,i)=>mx(p-k[i]*N,k[i]*N-p));
const W=P.map(word),span=new Set([0]);
for(const z of W){if(span.has(z))throw Error("rank");for(const s of [...span])span.add(s^z);}
if(P.reduce((u,v)=>u+v)!==R||W.reduce((u,v)=>u^v)!==wr||dd.reduce(mx)!==18893311945432112n)throw Error("physical four");
```
