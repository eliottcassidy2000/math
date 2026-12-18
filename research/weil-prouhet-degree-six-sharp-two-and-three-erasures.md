# Sixth-moment libraries can lose three switches at the sharp mark budget

With seventh-order vanishing at z=1, let e be the maximum number of whole switches lost. The sharp mark totals for e=0,1,2,3 are **142, 270, 398, 526**. The first case was obtained [independently with different layouts](https://github.com/eliottcassidy2000/math/blob/05f2eb31cb84d095b6de7143ce1d3032941642fc/research/weil-prouhet-degree-six-sharp-142-marks.md); [Hadamard proved 270 for one loss](https://github.com/eliottcassidy2000/math/blob/0a2f988a9d14c30efa32aab4d2d8cd00d9d78c46/research/prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md). This extends the sharp totals to two and three erasures, not wrong values of retained reports.

Use the same [Gloden size-seven ideal switch](https://www.daemonology.net/papers/pte.pdf) of fourteen marks. The four large parity switches use steps
```
1, 23, 41, 43, 47, 53, 139
1, 31, 59, 103, 107, 109, 223
1, 79, 89, 131, 137, 193, 263
1, 179, 211, 227, 241, 269, 281
```
Any subset of e+1 large switches and the ideal switch works for e≤3. Each large switch has 128 distinct subset sums. Any two large switches have coprime divided jumps in every integer radix because their nontrivial step orders are disjoint primes. For each large-small pair, the exact resultant certificate checks that no prime factor can witness a common rational root: no factor equals its step or is 1 modulo that step. The cyclotomic factors of the small switch are handled by their orders as in the [single-library proof](https://github.com/eliottcassidy2000/math/blob/05f2eb31cb84d095b6de7143ce1d3032941642fc/research/weil-prouhet-degree-six-sharp-142-marks.md). Thus every pair of survivors works. Separate translations also give disjoint writable sets if required and do not change universality.

The lower bound is (128(e+1)+14): at least e+1 switches must be nonzero at −1, else they can all be erased and divisor 3 remains at radix two. Each needs at least 128 marks by parity. There must also be at least e+2 switches in total, since a single survivor cannot be universally valid. Any remaining switch has at least 14 marks by Newton identities. No asserted bound beyond three erasures uses this finite search.

The replay uses exact order certificates for prime factors rather than a probable-prime cutoff. For a listed p, an element is checked to have order p−1 modulo p, with full certified factorization of p−1. A composite cannot have a unit of that order because its unit group is smaller.

```js
function div(a,b){let c=a.slice(),D=c.length-b.length;if(D<0)return null;let q=Array(D+1).fill(0n);for(let i=D;i>=0;i--){if(c[i+b.length-1]%b.at(-1))return null;q[i]=c[i+b.length-1]/b.at(-1);if(q[i])for(let j=0;j<b.length;j++)c[i+j]-=q[i]*b[j];}return c.some(x=>x!==0n)?null:q;}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function poly(A){let m=Math.max(...A.map(Math.abs)),p=Array(2*m+1).fill(0n);for(let i of A){p[m+i]++;p[m-i]--;}if(p.filter(Boolean).length!==14||p.some(x=>x>1n||x< -1n))return null;for(let j=0;j<7;j++){p=div(p,[-1n,1n]);if(!p)return null;}return p;}
function gl(f,k){return [-(f*f-k*f+k*k)*(-3*k*f*f+k**3+f**3),-(k-f)*(f+k)*(f*f-3*k*f+k*k)*f,(-f+2*k)*(-f*f-k*f+k*k)*k*f,(k-f)*(k-2*f)*(-f*f+k*f+k*k)*k,(k-f)*(f**4-2*k*f**3-k*k*f*f+k**4),-(k**4-2*f*k**3-k*k*f*f+4*k*f**3-f**4)*k,-(k**4-5*k*k*f*f+4*k*f**3-f**4)*f]}
const phi=[null];for(let n=1;n<=350;n++){let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;for(let d=1;d<n;d++)if(n%d===0)a=div(a,phi[d]);phi.push(a);}
function factor(p){let fac=[];for(let n=1;n<phi.length;n++)for(;;){if(p.length<phi[n].length)break;const q=div(p,phi[n]);if(!q)break;p=q;fac.push(n);}return [fac,p]}
const A=[-51,-33,-24,7,13,38,50];
const R0=poly(A), Z=factor(R0);if(Z[0].join()!=="2,3,4,5,7,11,13,17,19")throw "cyclotomic list";
const Qn=Z[1].map(Number);const Q=Qn.map(x=>BigInt(-x));const d=Q.length-1;
const mulX=a=>{let u=a.at(-1);return Array.from({length:d},(_,i)=>(a[i-1]??0n)-u*Q[i]);}
function det(B){let M=B.map(x=>x.slice()),s=1n,prev=1n;for(let k=0;k<M.length-1;k++){if(!M[k][k]){let i=k+1;while(i<M.length&&!M[i][k])i++;if(i===M.length)return 0n;[M[k],M[i]]=[M[i],M[k]];s=-s}const p=M[k][k];for(let i=k+1;i<M.length;i++){for(let j=k+1;j<M.length;j++){let z=M[i][j]*p-M[i][k]*M[k][j];if(z%prev)throw k;M[i][j]=z/prev}M[i][k]=0n}prev=p;}return s*M.at(-1).at(-1);}
function resultant(n){let a=Array(d).fill(0n);a[0]=1n;let u=Array(d).fill(0n);for(let i=0;i<n;i++){u=u.map((x,j)=>x+a[j]);a=mulX(a);}const M=[];for(let i=0;i<d;i++){M.push(u);u=mulX(u);}const D=det(M);return D<0n?-D:D;}


const sets=[[1,23,41,43,47,53,139],[1,31,59,103,107,109,223],[1,79,89,131,137,193,263],[1,179,211,227,241,269,281]],factors={"23":[],"31":["61"],"41":["409"],"43":[],"47":["563"],"53":["23","23"],"59":["353"],"79":["132403"],"89":["18063439"],"103":["7454933"],"107":["166295119"],"109":["185509061"],"131":["97275883"],"137":["145503041"],"139":["22467568297"],"179":["200580674611"],"193":["33581","562785683"],"211":["3797","1804950547"],"223":["1719823199088637"],"227":["18217184059411"],"241":["185569","13075963027"],"263":["16932924214717691"],"269":["83083899617789569"],"281":["60133","3801367","660349"]};
const C={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"67":["2",["2","3","11"]],"71":["7",["2","5","7"]],"73":["5",["2","2","2","3","3"]],"79":["3",["2","3","13"]],"83":["2",["2","41"]],"89":["3",["2","2","2","11"]],"103":["5",["2","3","17"]],"107":["2",["2","53"]],"109":["6",["2","2","3","3","3"]],"113":["3",["2","2","2","2","7"]],"127":["3",["2","3","3","7"]],"131":["2",["2","5","13"]],"137":["3",["2","2","2","17"]],"139":["2",["2","3","23"]],"151":["6",["2","3","5","5"]],"167":["5",["2","83"]],"179":["2",["2","89"]],"181":["2",["2","2","3","3","5"]],"193":["5",["2","2","2","2","2","2","3"]],"197":["2",["2","2","7","7"]],"211":["2",["2","3","5","7"]],"223":["3",["2","3","37"]],"227":["2",["2","113"]],"241":["7",["2","2","2","2","3","5"]],"263":["5",["2","131"]],"269":["2",["2","2","67"]],"277":["5",["2","2","3","23"]],"281":["3",["2","2","2","5","7"]],"353":["3",["2","2","2","2","2","11"]],"373":["2",["2","2","3","31"]],"401":["3",["2","2","2","2","5","5"]],"409":["21",["2","2","2","3","17"]],"439":["15",["2","3","73"]],"487":["3",["2","3","3","3","3","3"]],"509":["2",["2","2","127"]],"563":["2",["2","281"]],"1019":["2",["2","509"]],"1051":["7",["2","3","5","5","7"]],"1531":["2",["2","3","3","5","17"]],"1663":["3",["2","3","277"]],"1933":["5",["2","2","3","7","23"]],"2039":["7",["2","1019"]],"2927":["5",["2","7","11","19"]],"3797":["2",["2","2","13","73"]],"4027":["3",["2","3","11","61"]],"4591":["11",["2","3","3","3","5","17"]],"5011":["2",["2","3","5","167"]],"5531":["10",["2","5","7","79"]],"6701":["2",["2","2","5","5","67"]],"10093":["2",["2","2","3","29","29"]],"10427":["2",["2","13","401"]],"11551":["7",["2","3","5","5","7","11"]],"11689":["7",["2","2","2","3","487"]],"14249":["3",["2","2","2","13","137"]],"16631":["19",["2","5","1663"]],"16633":["15",["2","2","2","3","3","3","7","11"]],"22067":["2",["2","11","17","59"]],"27809":["3",["2","2","2","2","2","11","79"]],"30553":["5",["2","2","2","3","19","67"]],"31531":["2",["2","3","5","1051"]],"33581":["2",["2","2","5","23","73"]],"44531":["2",["2","5","61","73"]],"53609":["3",["2","2","2","6701"]],"60133":["6",["2","2","3","5011"]],"111227":["2",["2","19","2927"]],"127747":["2",["2","3","3","47","151"]],"132403":["3",["2","3","22067"]],"143807":["5",["2","13","5531"]],"185569":["7",["2","2","2","2","2","3","1933"]],"189187":["2",["2","3","31531"]],"211187":["2",["2","23","4591"]],"660349":["2",["2","2","3","3","13","17","83"]],"680341":["2",["2","2","3","5","17","23","29"]],"1481897":["3",["2","2","2","13","14249"]],"2594437":["2",["2","2","3","13","16631"]],"3801367":["3",["2","3","3","211187"]],"7454933":["2",["2","2","61","30553"]],"18063439":["7",["2","3","181","16633"]],"19918057":["7",["2","2","2","3","71","11689"]],"25944371":["10",["2","5","2594437"]],"97275883":["5",["2","3","11","53","27809"]],"145503041":["3",["2","2","2","2","2","2","5","223","2039"]],"166295119":["3",["2","3","11","47","53609"]],"185509061":["3",["2","2","5","11","73","11551"]],"281392841":["3",["2","2","2","5","17","41","10093"]],"311332453":["2",["2","2","3","25944371"]],"562785683":["2",["2","281392841"]],"1072800221":["2",["2","2","5","373","143807"]],"1804950547":["2",["2","3","7","29","1481897"]],"2519371741":["6",["2","2","3","5","4027","10427"]],"22467568297":["5",["2","2","2","3","47","19918057"]],"200580674611":["2",["2","3","5","6686022487"]],"6686022487":["3",["2","3","11","13","61","127747"]],"1719823199088637":["5",["2","2","3","3","44531","1072800221"]],"18217184059411":["3",["2","3","5","7","37","107","197","111227"]],"13075963027":["2",["2","3","7","311332453"]],"16932924214717691":["2",["2","5","439","1531","2519371741"]],"83083899617789569":["13",["2","2","2","2","2","2","2","3","41","41","189187","680341"]]};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,k,p){let x=1n;while(k){if(k&1n)x=x*a%p;a=a*a%p;k>>=1n;}return x;}
const passed=new Set([2n]);
function prove(p){
 if(passed.has(p))return;
 const [g,fs]=C[p],a=BigInt(g),F=fs.map(BigInt);
 if(F.reduce((x,y)=>x*y,1n)!==p-1n||pow(a,p-1n,p)!==1n)throw [p,"order base"];
 for(const q of F){
  if(q>=p||gcd(pow(a,(p-1n)/q,p)-1n,p)!==1n)throw [p,q,"order"];
  prove(q);
 }
 passed.add(p);
}
const used=new Set();
for(const S of sets){
 let sums=[0];for(const s of S)sums=sums.concat(sums.map(x=>x+s));
 if(new Set(sums).size!==128||S.some(s=>s%2===0))throw "layout";
 for(const s of S.slice(1)){
  if(used.has(s))throw "shared order";used.add(s);prove(BigInt(s));
  const r=factors[s].reduce((u,p)=>{
   prove(BigInt(p));if(p===String(s)||BigInt(p)%BigInt(s)===1n)throw [s,p,"linear root"];return u*BigInt(p);
  },1n);if(resultant(s)!==r*r)throw [s,"resultant"];
 }
}

```
