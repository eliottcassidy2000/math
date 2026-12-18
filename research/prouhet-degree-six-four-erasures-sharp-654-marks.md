# Four sixth-moment switch erasures: exactly 654 marks

Extend [Weil's three-erasure construction](https://github.com/eliottcassidy2000/math/blob/ef5e21939e88811c7ec6cd4225264f560e082baa/research/weil-prouhet-degree-six-sharp-two-and-three-erasures.md) by certifying six new prime step orders against the same 14-mark Gloden switch. The exact all-integer-radix bound for four erased switches is **654 = 5·128+14**. This is literal gcd (no hidden radix-power stripping), with all six templates starting at zero in the layout below.

At least five switches with nonzero value at −1 are needed: otherwise erase them and radix b=2 leaves the unwanted divisor 3. Each requires at least 128 marks from the signed odd-position count divisibility at moment order six. There must be at least six templates total because a sole survivor valid at every radix would have divided polynomial ±1, incompatible with unit switch coefficients. Newton's identities force at least 14 marks in one additional template. The lower bound follows as in the three-erasure result.

For the upper bound retain the small Gloden stencil and use five large switches with these step lists:
```
1, 23, 31, 43, 193, 401, 491
1, 41, 53, 131, 179, 347, 439
1, 107, 139, 211, 223, 241, 269
1, 47, 59, 89, 227, 281, 487
1, 79, 103, 109, 137, 263, 499
```
Each list has 128 distinct subset sums. Nontrivial step orders of different large switches are disjoint primes, so their divided jumps are coprime at every radix by the order test. For any large-small pair the norm certificate in the earlier note, extended by the exact replay below, excludes every prime-field common root. For a prime step s the only possible characteristic p of an actual common radix is p=s or p≡1 mod s. Every new norm factor fails both checks. Thus each surviving pair has gcd one after dividing the common moment factor. Since all templates are anchored, factor b from translation never arises.

The thirty certified prime orders in this construction sum to 5942. The largest of five six-order sums is even and at least 1190. Adding step 1 and counting from slot zero gives a shared-width lower bound 1192 **for this fixed prime bank**. The displayed lists attain it, with spans 1184, 1192, 1192, 1192, 1192. No global width minimum is asserted. No statement about prime-weighted cancellation is implied.

## Exact replay of new orders

The previous note verifies the other 24 orders and the small stencil. The code checks all subset sums and order disjointness, plus new norms and the recursive full order certificates proving the new factors prime. A unit of order p−1 modulo p forces p to be prime. Norms are computed as determinants of multiplication by [s] in the monic quotient by Q up to sign, equivalently resultants.
```js
const A=[0,18,27,58,64,89,101],B=[1,13,38,44,75,84,102];
const P=Array(103).fill(0n);for(const i of A)P[i]=1n;for(const i of B)P[i]=-1n;const Q=P.slice();for(let k=0;k<7;k++){let t=0n;for(let i=Q.length-1;i>=0;i--){let u=Q[i];Q[i]=t;t+=u;}if(t)throw Error();Q.pop();}
const abs=n=>n<0n?-n:n;
function det(M){let d=1n,s=1n;for(let i=0;i<M.length-1;i++){if(!M[i][i]){let j=M.findIndex((r,j)=>j>i&&r[i]);if(j<0)return 0n;[M[i],M[j]]=[M[j],M[i]];s=-s;}const p=M[i][i];for(let j=i+1;j<M.length;j++)for(let k=i+1;k<M.length;k++)M[j][k]=(M[j][k]*p-M[j][i]*M[i][k])/d;for(let j=i+1;j<M.length;j++)M[j][i]=0n;d=p;}return abs(s*M.at(-1).at(-1));}
function norm(q){const c=Array(q).fill(0n);for(let i=0;i<Q.length;i++)c[i%q]+=Q[i];const M=Array.from({length:q-1},(_,i)=>Array.from({length:q-1},(_,j)=>c[(i-j+q)%q]-c[(q-1-j+q)%q]));return det(M);}
function prime(q){for(let p=2;p*p<=q;p++)if(q%p===0)return false;return q>=2;}

function norm2(q){const d=Q.length-1;const c=Array(d).fill(0n);let u=Array(d).fill(0n);u[0]=1n;const step=w=>{const t=w[d-1]/Q[d];const v=[0n,...w.slice(0,-1)];for(let i=0;i<d;i++)v[i]-=t*Q[i];return v;};for(let j=0;j<q;j++){for(let i=0;i<d;i++)c[i]+=u[i];u=step(u);}u=c;const M=Array.from({length:d},()=>Array(d));for(let j=0;j<d;j++){for(let i=0;i<d;i++)M[i][j]=u[i];u=step(u);}return det(M);}
const data=[[347,"1075334444489647109075526663738504915389185369",["32792292455539718016037"]],[401,"252170965007328957218262193372558058305388106649",["502166272271773502486843"]],[439,"7507921482083397377773612613963992818380034224967742780321",["2633","2537419","12969308307034473157"]],[487,"949387158292719489467901873392144379717822831696396263419921",["974365002600524178672866877161"]],[491,"83416607607708497006497816762774414824740428441765656213587961481",["288819333853723333121980250618941"]],[499,"301032657613433242556205661275443440716353936150762986766024689",["128138209","135402959504003453061113"]]];
const lists=[[1,23,31,43,193,401,491],[1,41,53,131,179,347,439],[1,107,139,211,223,241,269],[1,47,59,89,227,281,487],[1,79,103,109,137,263,499]];
const certificates={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"73":["5",["2","2","3","2","3"]],"79":["3",["2","3","13"]],"83":["2",["2","41"]],"89":["3",["2","2","2","11"]],"101":["2",["2","5","2","5"]],"103":["5",["2","3","17"]],"107":["2",["2","53"]],"113":["3",["2","2","2","2","7"]],"127":["3",["2","3","3","7"]],"131":["2",["2","5","13"]],"173":["2",["2","2","43"]],"179":["2",["2","89"]],"193":["5",["2","2","2","2","2","2","3"]],"197":["2",["2","7","2","7"]],"227":["2",["2","113"]],"233":["3",["2","2","2","29"]],"271":["6",["2","3","3","3","5"]],"293":["2",["2","2","73"]],"331":["3",["2","3","5","11"]],"347":["2",["2","173"]],"359":["7",["2","179"]],"373":["2",["2","2","3","31"]],"401":["3",["2","2","5","2","2","5"]],"439":["15",["2","3","73"]],"443":["2",["2","13","17"]],"449":["3",["2","2","2","2","2","2","7"]],"487":["3",["2","3","3","3","3","3"]],"491":["2",["2","5","7","7"]],"499":["7",["2","3","83"]],"619":["2",["2","3","103"]],"773":["2",["2","2","193"]],"857":["3",["2","2","2","107"]],"887":["5",["2","443"]],"953":["3",["2","2","2","7","17"]],"1039":["3",["2","3","173"]],"1697":["3",["2","2","2","2","2","53"]],"2237":["2",["2","2","13","43"]],"2243":["2",["2","19","59"]],"2477":["2",["2","2","619"]],"2633":["3",["2","2","2","7","47"]],"2969":["3",["2","2","2","7","53"]],"3253":["2",["2","2","3","271"]],"4639":["3",["2","3","773"]],"6373":["2",["2","2","3","3","3","59"]],"7793":["3",["2","2","2","2","487"]],"8389":["6",["2","2","3","3","233"]],"18787":["2",["2","3","31","101"]],"22283":["2",["2","13","857"]],"32531":["2",["2","5","3253"]],"34849":["7",["2","2","2","3","11","2","2","3","11"]],"75149":["2",["2","2","18787"]],"83891":["2",["2","5","8389"]],"102059":["2",["2","11","4639"]],"104831":["22",["2","5","11","953"]],"121343":["5",["2","13","13","359"]],"139067":["2",["2","31","2243"]],"150299":["2",["2","75149"]],"421313":["3",["2","2","2","2","2","2","29","227"]],"836377":["7",["2","2","2","3","34849"]],"842627":["2",["2","421313"]],"980893":["2",["2","2","3","3","11","2477"]],"2096621":["3",["2","2","5","104831"]],"2537419":["2",["2","3","13","32531"]],"3020077":["5",["2","2","3","3","83891"]],"3345509":["2",["2","2","836377"]],"4261979":["2",["2","7","293","1039"]],"5885359":["3",["2","3","980893"]],"6691019":["2",["2","3345509"]],"128138209":["17",["2","2","2","2","2","3","11","121343"]],"147767131":["7",["2","3","3","5","7","79","2969"]],"171895909":["2",["2","2","3","17","842627"]],"205920769":["7",["2","2","2","2","2","2","2","2","2","3","79","1697"]],"440447939":["6",["2","7","31","131","127","61"]],"670930927":["7",["2","3","19","5885359"]],"733817351":["7",["2","5","5","7","2096621"]],"26722608331":["2",["2","3","5","11","19","4261979"]],"32792292455539718016037":["2",["2","2","3","3","11","22283","139067","26722608331"]],"2338363938083":["2",["2","197","887","6691019"]],"502166272271773502486843":["2",["2","7","102059","150299","2338363938083"]],"12969308307034473157":["17",["2","2","3","3","7","103","373","7793","171895909"]],"154440576751":["6",["2","3","5","5","5","205920769"]],"2214465915001191315165606539":["2",["2","23","331","6373","147767131","154440576751"]],"974365002600524178672866877161":["3",["2","2","2","5","11","2214465915001191315165606539"]],"45996340631413":["2",["2","2","3","197","29","670930927"]],"288819333853723333121980250618941":["6",["2","2","3","5","41","127","61","449","733817351","45996340631413"]],"31712251609":["7",["2","2","2","3","3","440447939"]],"135402959504003453061113":["3",["2","2","2","79","2237","3020077","31712251609"]]};
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a)}
function pow(a,k,m){let x=1n;for(;k;k>>=1n,a=a*a%m)if(k&1n)x=x*a%m;return x}
const checked=new Set([2n]);
function verify(p){if(checked.has(p))return;
 const row=certificates[p];if(!row)throw Error("missing certificate "+p);
 const a=BigInt(row[0]),L=row[1].map(BigInt);
 if(L.reduce((u,q)=>u*q,1n)!==p-1n||pow(a,p-1n,p)!==1n)throw Error("order");
 for(const q of L){if(q>=p||gcd(pow(a,(p-1n)/q,p)-1n,p)!==1n)throw Error("witness");verify(q);}
 checked.add(p);
}
const used=new Set();
for(const L of lists){let T=[0];
 for(const s of L){T=T.concat(T.map(x=>x+s));if(s!==1){if(used.has(s)||!prime(s))throw Error("step");used.add(s);}}
 if(new Set(T).size!==128)throw Error("support");
}
for(const [s,R,F] of data){
 if(!used.has(s))throw Error("new step unused");
 let r=1n;for(const z of F){const p=BigInt(z);verify(p);if(p===BigInt(s)||p%BigInt(s)===1n)throw Error("visible radix");r*=p;}
 if(r*r!==BigInt(R)||norm2(s)!==BigInt(R))throw Error("norm");
}
```
