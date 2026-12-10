# Erdős #7: joint distortion on the five surviving cells

**Proved.** In the [unique six-extra shallow ternary chart](erdos7_unique_six_extra_leaf_pattern_erdos_20261210.md), each of the mod-175 and mod-245 primaries must be active after pure smooth rules, and the mod-49 primary must lie in the double column. The mod-125 primary lies in the long row, disjoint from mod 25. Each of \(11,55,77,385\) must have a label meeting the surviving first-digit chart, and at least **15 of the previously tracked nineteen late cofactors** must meet it. This does not rule out the remaining six-extra chart or the unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Keep the actual five-cell distribution

Start **after** the three mod-35 labels have removed cells from the original \(2\times4\) reference. The reference is now the five remaining cells of absolute mass \(1/7\): a long row of four cells and a short row of one cell. The double column contains the one short cell. Conditional on the first-digit cell the 5-adic and 7-adic suffixes are independent uniform. Leave this joint reference untouched throughout distortion at primes \(p\ge11\).

At a late stage the conditional Haar coverage \(\alpha_p\) is at most the sum of terms \(p^{-e}\) times indicators that all earlier-coordinate parts of the one label at each cofactor match (take \(p^e\) as the late factor). Under distortion, the cost is bounded by \(\mathbb E[(\alpha_p-\delta_p)_+]/(1-\delta_p)\), and conditioning on preceding coordinates the \(r\)-adic class probability after distortion is at most \(1/((1-\delta_r)r^e)\). These are [Dai–Li–Li–Yi, Lemmas 2.1 and 2.4](https://arxiv.org/html/2611.15110v1#S2.SS1); they do not need the *initial* reference on 5 and 7 to be a product. First eliminate the distorted coordinates in reverse order using their [comonotone comparison, Lemma 2.5](https://arxiv.org/html/2611.15110v1#S2.SS2), applied conditionally on the preceding coordinates and with subsequent comparison variables held fixed. Each earlier late prime is then represented by an independent variable \(E_r\) with \(\Pr(E_r\ge e)=1/((1-\delta_r)r^e)\) for \(e\ge1\). The coefficients in the remaining early-coordinate sum are nonnegative. The same comparison works with any fixed list of missing cofactors omitted.

Now **compress rows, then columns**:
* Fix both suffixes, the column, and the comparison variables. Move every label with a specified mod-5 digit into the long row, preserving suffix labels. In the double column, if \(A\) is the wildcard contribution and \(x,y\) the two row-specific contributions, convexity gives \(\Phi(A+x)+\Phi(A+y)\le\Phi(A+x+y)+\Phi(A)\) for the nondecreasing convex hinge \(\Phi\). In a one-cell column there is only the long row, so this can only increase the hinge.
* With rows now compressed, fix both suffixes and the row. Move every label with a specified mod-7 digit into the double column. In the long row merge the four equal-weight column contributions using the same inequality, and in the short row there is only the double column.
* Within each cell, compress the suffix events by the conditional version of Lemma 2.5, independently on the two suffix coordinates. In the distinguished row the maximum prefix depth \(E_5\ge1\) has \(\Pr(E_5=e)=4/5^e\); outside it, \(E_5=0\). In the distinguished column similarly \(\Pr(E_7=e)=6/7^e\) on \(e\ge1\), and zero outside it.

Thus the initial scalar divisor count \((1+E_5)(1+E_7)\) is a mixture with weights \(1/5,3/5,1/5\) on both positive, only 5 positive, only 7 positive, respectively. The positive depths are independent *within* the both-positive cell. In particular the joint frequency \(1/5\) is not the product of the marginals. The upper surrogate for \(\alpha_p\), after allowing all cofactor terms, is
\[
 V_p/(p-1),\qquad V_p=(1+E_5)(1+E_7)\prod_{11\le r<p}(1+E_r).
\]
If \(dp^e\) has no label on the chart, omit \(p^{-e}{\bf1}_{d\mid R}\) from this sum, where \(R=5^{E_5}7^{E_7}\prod_{11\le r<p}r^{E_r}\).

## The new margins

With the thresholds in the replay, the total late-primary mass is at most
\[
 B=0.672055556237754874220623
\]
in units of the five-cell reference. For the finite stages track lower-rounded masses and upper-rounded full first and third moments. On missing states use the smaller of the two moment bounds, from \((z-a)_+\le z\) and \((z-a)_+\le4z^3/(27a^2)\). After \(10^5\), use \(\delta_p=1/2\), the third-moment growth coefficient \(\beta=15\) and the stage coefficient \(32/27\) in [Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2.SS3) with \(\ell=9\). These coefficients apply since \(2(7p^2-2p+1)/(p-1)^3\le15/(p-1)\) here. The 9592-prime count and rational check \((11/4)^9<9591\) certify the tail input. The compression comparison allows the same upward moment recursion as the rectangular chart, but it starts from the exact mixture above.

The [exact smooth slack identity](erdos7_six_extra_remaining_grid_slack_125_625_343_20261210.md) is in absolute Haar mass. Its floor \(13/140\) becomes \(13/20\) after conditioning on the five cells. Inactive 175 adds \(1/25\) in these units; inactive 245 or a one-cell mod-49 placement adds \(1/35\). Even the latter floor \(19/28\) exceeds \(B\). The absolute slack left is at most \((B-13/20)/7<0.003151\). A short-row 125 costs at least \((3/7)/125\) in that identity; a 125 outside the grid or swallowed by 25 costs at least \((23/42)/125\). Both exceed the new slack. This gives the unconditional long-row 125 placement within the six-extra branch.

For late absences, subtract the clipped expectation \(\mathbb E\min\{(V_p/(p-1)-\delta_p)_+,\sum_{\rm missing}p^{-e}{\bf1}_{d\mid R}\}/(1-\delta_p)\) **inside each stage** as in [the earlier late-bank test](erdos7_six_chart_late_cofactor_bank_erdos_20261210.md). The retained rational tuples suffice: forbidding any one of \(11,55,77,385\) costs more than \(B-13/20\), and on the nineteen-element bank the least certified cost of five missing is \(0.028127410900063782879178>B-13/20\). The four-miss test by itself does not contradict the floor.

## Exact replay


```js
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const ratio=(p,m)=>{const s=p-1n;return m===1?[2n*p-1n,s]:[s**3n+p*(7n*p*p-2n*p+1n),s**3n];};
const joint=m=>{
 const [u,v]=ratio(5n,m),[x,y]=ratio(7n,m);
 return cd(W*(u*x+3n*u*y+v*x),5n*v*y);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,u,v] of [[1n,true,true],[3n,true,false],[1n,false,true]])
for(let i=u?1:0;i<=(u?E:0);i++)for(let j=v?1:0;j<=(v?E:0);j++){
 const n=W*c*(u?4n:1n)*(v?6n:1n),d=5n*5n**BigInt(i)*7n**BigInt(j),k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+n/d);
}
for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail};}

const B=672055556237754874220623n, W=10n**24n;
const r=replay(table,300,280);
if(r.all!==B || 28n*B>=19n*W)throw Error("late bound");
if(125n*7n*(20n*B-13n*W)>=3n*20n*7n*W)throw Error("125 short-row slack");
if(125n*42n*(20n*B-13n*W)>=23n*20n*7n*W)throw Error("125 missed/nested slack");

const P=[11,13,17,19,23], bank=[[11,55,77,385,275,121],[13,65,91,143],[17,85,119],[19,95,133],[23,115,161]];
function calc(list){
 const p=P.filter(p=>list[0]%p===0).at(-1),S=BigInt(p-1),pn=BigInt(p),H=BigInt(table[p]),c=1000n-H;
 let M=1n;
 const rows=list.map(q=>{let d=q,u=1n;while(d%p===0){d/=p;u*=pn;}if(u>M)M=u;return[BigInt(d),u];});
 let T=0n;const E=P.filter(q=>q<p);
 const add=(R,k,n,b)=>{const z=1000n*k-H*S;if(z<=0n)return;let loss=0n;for(const[d,u]of rows)if(R%d===0n)loss+=M/u;const a=z*M,l=1000n*S*loss;
 T+=(W*n*(a<l?a:l))/(b*c*S*M);
 };
 function go(j,R,k,n,b){
   if(j===E.length){add(R,k,n,b);return;}
   const r=E[j],q=BigInt(r),c=1000n-BigInt(table[r]);
   let D=1n;
   for(let e=0;e<=5;e++){if(!e)go(j+1,R,k,n*(c*q-1000n),b*c*q);else go(j+1,R*D,k*BigInt(e+1),n*1000n*(q-1n),b*c*D*q);D*=q;}
 }
 for(const [w,a,b] of [[1n,1,1],[3n,1,0],[1n,0,1]])
 for(let i=a;i<=(a?8:0);i++)for(let j=b;j<=(b?8:0);j++)
 go(0,5n**BigInt(i)*7n**BigInt(j),BigInt((i+1)*(j+1)),w*(a?4n:1n)*(b?6n:1n),5n*5n**BigInt(i)*7n**BigInt(j));
 return T;
}
const budget=20n*B-13n*W;
for(const d of [11,55,77,385])if(20n*calc([d])<=budget)throw Error("forced singleton");
let C=new Map([[0,0n]]);
for(const A of bank){
 const h=new Map([[0,0n]]);
 for(let m=1;m<1<<A.length;m++){
  const q=A.filter((x,j)=>m>>j&1),v=calc(q);
  if(!h.has(q.length)||v<h.get(q.length))h.set(q.length,v);
 }
 const d=new Map();
 for(const [i,a]of C)for(const[j,b]of h)if(!d.has(i+j)||a+b<d.get(i+j))d.set(i+j,a+b);
 C=d;
}
if(C.get(5)!==28127410900063782879178n||20n*C.get(5)<=budget||20n*C.get(4)>budget)throw Error("bank frontier");
console.log(String(r.T),String(r.tail),String(r.all),String(C.get(5)));

```
