# Exactly 503 norm-118 cycle lists pass every rational Gram test

In the conditional Moore-57 norm-118 problem, let R be a disjoint union of simple cycles on 59 vertices and G=7I+J−R. Exactly **503** unordered cycle lists make G rationally congruent to the identity. This means only that G admits a square Gram factor with *rational* entries. It is strictly weaker than a 0/1 incidence matrix and weaker still than embedding in the Moore graph. The 503 lists are the exact scope of this rational obstruction; further rational isometry tests on this Gram alone cannot eliminate them.

## The last places

The [5-adic residue test](https://github.com/eliottcassidy2000/math/blob/9681531d8621adacbf061e5fd730244015df3842/research/moore57-norm118-complete-rational-five-adic-cycle-test.md) and [inert-prime Fibonacci test](https://github.com/eliottcassidy2000/math/blob/f1c3b7714c3a520e2df926601c6d767b4981d8e0/research/moore57-norm118-inert-prime-fibonacci-residue-screen.md) cover every odd place other than 3. At a split odd prime other than 3 or 5, a nonzero odd-valuation cycle residue is a binary form of square signed discriminant, thus hyperbolic. At an inert prime it is the nonzero even-dimensional Witt class, as in the previous test. Factoring every F_(2l), 3≤l≤59, inventories all such places; 41 odd unramified inert primes are involved; they leave 616 lists. The real form is positive definite before bordering, as required.

For p=2 and p=3 diagonalize each cycle form 7I−A_cycle using its leading principal minors. Write P₀=1, P₁=7, and P_i=7P_(i−1)−P_(i−2). The diagonal entries are P_i/P_(i−1) for i=1,…,l−1, followed by 5 F_(2l)²/P_(l−1). Append the bordered unit-equivalent contribution −64/5. The cycle determinants have squareclass 5, so all between-cycle Hilbert terms are (5,5)_p=1 at these two primes, and all border-cycle terms are (5,−5)_p=1. Use the Hilbert symbol formulas in [Serre, *A Course in Arithmetic*, Chapter III](https://www.math.purdue.edu/~jlipman/MA598/Serre-Course%20in%20Arithmetic.pdf#page=29). Of the 616 lists left by all odd unramified inert tests and the test at five, exactly 503 have Hasse invariant +1 at both remaining primes. Thus the bordered form agrees with I₅₉⊥⟨−1⟩ in dimension, determinant and Hasse invariant everywhere. The Hasse–Minkowski theorem and Witt cancellation yield the rational isometry. No local integral equivalence is inferred.

## Finite replay

Factoring uses no heuristic in the certificate: the listed factors multiply to F_(2l) and each factor passes the first thirteen strong probable-prime bases under the proven [Sorenson–Webster threshold](https://arxiv.org/abs/1509.00864). The factors are far below the threshold. Each scan uses exactly one term per cycle.

```js
const fact=[null,null,null,["2","2","2"],["3","7"],["5","11"],["2","2","2","2","3","3"],["13","29"],["3","7","47"],["2","2","2","17","19"],["3","5","11","41"],["89","199"],["2","2","2","2","2","3","3","7","23"],["233","521"],["3","13","29","281"],["2","2","2","5","11","31","61"],["3","7","47","2207"],["1597","3571"],["2","2","2","2","3","3","3","17","19","107"],["37","113","9349"],["3","5","7","11","41","2161"],["2","2","2","13","29","211","421"],["3","43","89","199","307"],["139","461","28657"],["2","2","2","2","2","2","3","3","7","23","47","1103"],["5","5","11","101","151","3001"],["3","233","521","90481"],["2","2","2","17","19","53","109","5779"],["3","7","7","13","29","281","14503"],["59","19489","514229"],["2","2","2","2","3","3","5","11","31","41","61","2521"],["557","2417","3010349"],["3","7","47","1087","2207","4481"],["2","2","2","89","199","19801","9901"],["3","67","1597","3571","63443"],["5","11","13","29","71","911","141961"],["2","2","2","2","2","3","3","3","7","17","19","23","107","103681"],["73","149","2221","54018521"],["3","37","113","9349","29134601"],["2","2","2","79","233","521","859","135721"],["3","5","7","11","41","47","1601","2161","3041"],["2789","59369","370248451"],["2","2","2","2","3","3","13","29","83","211","281","421","1427"],["6709","144481","433494437"],["3","7","43","89","199","263","307","881","967"],["2","2","2","5","11","17","19","31","61","181","541","109441"],["3","139","461","4969","28657","275449"],["6643838879","2971215073"],["2","2","2","2","2","2","2","3","3","7","23","47","769","1103","2207","3167"],["13","29","97","6168709","599786069"],["3","5","5","11","41","101","151","401","3001","570601"],["2","2","2","919","1597","3469","3571","6376021"],["3","7","103","233","521","90481","102193207"],["953","55945741","119218851371"],["2","2","2","2","3","3","3","3","17","19","53","107","109","5779","11128427"],["5","11","11","89","199","331","661","39161","474541"],["3","7","7","13","29","47","281","14503","10745088481"],["2","2","2","37","113","229","797","9349","54833","95419"],["3","59","347","19489","514229","1270083883"],["353","709","8969","336419","2710260697"]];
const F=[0n,1n],P=[1n,7n];
for(let j=2;j<=118;j++){F[j]=F[j-1]+F[j-2];if(j<=59)P[j]=7n*P[j-1]-P[j-2];}
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n];
function pow(a,n,m){let r=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)r=r*a%m;return r;}
function prime(n){
 if(n<2n||n>=3317044064679887385961981n)throw Error("range");
 for(const a of bases)if(n%a===0n)return n===a;
 let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 for(const a of bases){let x=pow(a,d,n);if(x===1n||x===n-1n)continue;let k=1;for(;k<s;k++){x=x*x%n;if(x===n-1n)break;}if(k===s)return false;}return true;
}
const J=fact.map(a=>a&&a.map(BigInt));
for(let l=3;l<=59;l++)if(J[l].reduce((s,p)=>s*p,1n)!==F[2*l]||J[l].some(p=>!prime(p)))throw Error("factor");
const inert=[...new Set(J.flat().filter(p=>p>5n&&(p%5n===2n||p%5n===3n)))];
const V=Array(60).fill(0n);
for(let l=3;l<=59;l++)for(let p of J[l]){const j=inert.indexOf(p);if(j>=0)V[l]^=1n<<BigInt(j);}
function unit(n,p,m){let k=0;while(n%p===0n){n/=p;k++;}return[k&1,Number((n%m+m)%m)];}
function label([n,d],p){const m=p===2?8n:BigInt(p),[a,u]=unit(n,BigInt(p),m),[b,v]=unit(d,BigInt(p),m);let inv=1;while((inv*v)%Number(m)!==1)inv++;return[a^b,u*inv%Number(m)];}
function sym([x,u],[y,v],p){if(p===2)return ((u-1)*(v-1)/4+x*(v*v-1)/8+y*(u*u-1)/8)&1;
 return (x*y+x*(v===2?1:0)+y*(u===2?1:0))&1;}
const H={};
for(let p of [2,3]){H[p]=[];
 if(sym(label([5n,1n],p),label([5n,1n],p),p)||sym(label([5n,1n],p),label([-64n,5n],p),p))throw Error("cross symbol");
 for(let l=3;l<=59;l++){
 const q=Array.from({length:l},(_,i)=>label([i+1===l?5n*F[2*l]**2n:P[i+1],P[i]],p));let h=0;
 for(let j=0;j<l;j++)for(let k=j+1;k<l;k++)h^=sym(q[j],q[k],p);
 H[p][l]=h;
 }}
const count=[0,0,0,0];
function rec(n,m,c,u,g,e,f){if(!n){if(c%2===1){count[0]++;if(u!==1&&u!==4)return;count[1]++;if(g)return;count[2]++;if(!e&&!f)count[3]++;}return}
 for(let l=m;l<=n;l++){let h=l;while(h%5===0)h/=5;rec(n-l,l,c+1,u*h%5,g^V[l],e^H[2][l],f^H[3][l]);}}
rec(59,3,0,1,0n,0,0);
if(String(count)!=="14647,7328,616,503"||inert.length!==41)throw Error("count");
```
