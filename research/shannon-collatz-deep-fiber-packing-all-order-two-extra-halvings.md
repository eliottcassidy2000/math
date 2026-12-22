# Deep odd-fiber packing: 116 billion depth cutoff and two-extra-halving all-order window

Extend [Hadamard's low-orbit charge](https://github.com/eliottcassidy2000/math/commit/8d614c5a8334651d9b21633b1425960b1b6e292d), [Euler's 212,111,850 simple-path cutoff](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630), and [Kaczynski's all-order three-extra-halving window](https://github.com/eliottcassidy2000/math/commit/866a27fb863bb00ef5eebb85d869ac8878919a35) by transporting and substantially extending the older [two/three-step odd-fiber screen](https://github.com/eliottcassidy2000/math/commit/ed549dad079d3f5449c8688e385cb6ef5deb9b7a).

**Theorems (simple paths to target y>=3, positive rail).**
- Through h=116,640,000,000 odd inverses every longer total exponent gives a strictly larger physical predecessor than every shortest-exponent word.
- At all depths the exact affine correction product exceeds 1/8. Thus the physical minimum needs only the three total exponent budgets g,g+1,g+2, where g is the shortest feasible total exponent. This saves one extra-halving budget universally compared with the previous 1/16 window.

For a nonperiodic target every legal reverse path is simple. A common additional feasibility restriction on paths does not change these comparison bounds. No statement excludes an unknown periodic target or proves Collatz convergence.

## Screen the fibers by their smaller actual representative, not just by density

Let F be the accelerated odd Collatz map. On a simple reverse path v_1,...,v_h, the vertices v_i for i>=11 have distinct F^10 images (their images are among the earlier odd vertices already on the path). Apart from the final predecessor all are units mod 3. Omit at most eleven positions in the high part (ten near the target and a possible last nonunit); these can be charged at 1/(3(B+1)) each. All low sites, including omitted low sites, already fall under the certified orbital charge S_B<=0.229954486143 for B=10^7.

For every remaining odd unit x>B, replace it, purely for the reciprocal bound, by the smallest odd unit above B with the same F^10 image. These representatives are distinct and the replacement only increases 1/x. To bound the eligible representatives use all smaller-branch relations at depths k<=10 of total exponent j<=18, plus the exact one-branch screen and the inherited three-step gap two class. If any w<x is an odd unit above B with F^k(w)=F^k(x), x cannot be the minimal representative for F^10.

Write the accelerated iterate
    z=F^k(x)=(3^k x+C_0)/2^j,
where a composition of j into k positive exponents has carry C. The backward word with exponent composition summing to J<=j has candidate
    w=(2^J z-C)/3^k.
The modular test is C congruent to 2^J z mod 3^k but not mod 3^(k+1). This ensures integral w prime to 3, and the odd inverse word is actually legal: reducing the numerator mod 3 gives integrality of the last reverse block, dividing by 3 gives the corresponding condition for the preceding block, inducting back to w. The positive odd w determines its prescribed odd forward iterates. Use the largest carry C among those with the required mod-3^k digit and a different next digit, so for J=j a smaller w exists exactly when this C>C_0. For J<j and x>=B, all admissible w are smaller because
    w=2^(-d)x + (2^(-d)C_0-C)/3^k, d=j-J.
Both normalized carries are less than 2^(18-k), since each prefix exponent before odd i is at most j-(k-i+1); hence the absolute intercept is <65536. Thus for x>=2^d(B+65537), the witness is above B as well as below x. This includes the equal-time case d=0. The one-step relations x=5 mod24 and x=85 mod96 use d=2 and 4 respectively. For x=307 mod384 the earlier explicit depth-three relation w=x−2 uses d=0.

Crucial memory saving: the tests need only x modulo L=3*2^18, NOT a factor 3^(k+1) times the full dyadic bank. On a fixed word of total j<=18, shifting x by L shifts z by a multiple of 3^(k+1). This preserves exactly both the integrality and unit conditions. The j,J comparisons and carry comparisons are invariant too.

The following exact census of minimum available d, counting disjoint residues after choosing the best relation, results:
    d                 0     1     2    3   4
    excluded      95655 68513  8777  850  29
Of the 262144 odd unit classes, 88320 remain after all thresholds are active, a density 88320/786432=115/1024. No claim is made that these are all possible exclusions.

```js
const Jmax=18,K=10,L=3*2**Jmax;
const maps=Array.from({length:K+1},()=>Array.from({length:Jmax+1},()=>new Map()));
function add(k,J,c){
 let pk=3**k,rem=c%pk,d=Math.floor(c/pk)%3,m=maps[k][J],v=m.get(rem);
 if(!v){v=[-1,-1,-1];m.set(rem,v)}v[d]=Math.max(v[d],c);
}
function rec(k,J,c){
 if(k>=2)add(k,J,c);if(k===K)return;
 for(let a=1;J+a<=Jmax;a++)rec(k+1,J+a,3*c+2**J);
}
rec(0,0,0);
function odd(x){let y=3*x+1,a=0;while(y%2===0){y/=2;a++}return [a,y]}
let counts=Array(Jmax).fill(0);
for(let r=1;r<L;r+=2){
 if(r%3===0)continue;
 let d=Infinity;
 if(r%24===5)d=2;
 if(r%96===85)d=Math.min(d,4);
 if(r%384===307)d=0;
 let x=r+L,y=x,j=0,c0=0;
 for(let k=1;k<=K;k++){
  let [a,z]=odd(y);y=z;c0=3*c0+2**j;j+=a;
  if(j>Jmax)break;
  if(k===1||d===0)continue;
  let pk=3**k;
  for(let J=j;J>=k&&j-J<d;J--){
   let t=(2**J*(z%(pk*3)))%(pk*3),v=maps[k][J].get(t%pk);
   if(!v)continue;
   let digit=Math.floor(t/pk),c=Math.max(v[(digit+1)%3],v[(digit+2)%3]);
   if(c>=0&&(J<j||c>c0)){d=j-J;break;}
  }
 }
 if(Number.isFinite(d))counts[d]++;
}
if(counts.slice(0,5).join()!=="95655,68513,8777,850,29"||counts.slice(5).some(Boolean))throw Error("residue screen");
```

## Convert the screen to a height-dependent integral bound

Let t_d=2^d(B+65537)+L. This plus-L slack ensures each excluded progression has count at least (x−t_d)_+/L for x>B. The odd-unit count in (B,x] is at most (x−B)/3+1 (B=4 mod6). Thus the eligible representative counting function A(x) satisfies
    A(x)<=1+G(x),
    G(x)=(x−B)/3−Σ_d n_d (x−t_d)_+/L.
Its slopes in successive intervals are (262144,166489,97976,89199,88349,88320)/L. They are positive, and G(B)=0. For the h largest possible reciprocal weights, sort representative heights x_j; x_j>=G^(-1)(j−1). Hence their sum is at most 1/B+∫_B^H G'(x) dx/x, where G(H)=h (using monotonicity on the inverse integral and slightly overcounting the final interval). Add the low charge and eleven omitted high positions, divide reciprocal sum by 3, and use log(1+1/(3x))<=1/(3x).

For h=116640000000 the exact H is 91729144663095571/88320; the rational certificate below gives slack >3.72e−7 beneath log 2. Every longer word with at least one extra halving then has larger actual starting height.

For **unbounded depth**, split at X=9*2^53. For the portion B<x<X, replacement by minimal F^10 representatives above B stays within X. Bound the entire feasible reciprocal sum in this section by the same partial summation 1/B+∫_B^X G'(x) dx/x; count the omitted high positions once. For x>=X apply Kaczynski's dyadic forward-image packing *to the original physical path*, shells k>=53. This separation is important because a canonical representative need not be on that physical path. In these shells the optimized finite sum through 300 is at most 943544733552/10^12, and the unchanged rational infinite tail is at most 17200630971/10^12. The low charge is 229954486143/10^12. Including the middle integral and boundary charge gives

    total negative log correction < 2.075601158 < 3 log 2.

Thus if L>=g+3 the real predecessor is strictly greater than 2^g y/3^h, whereas every minimum-time predecessor is strictly smaller. Only g,g+1,g+2 can attain the physical minimum.

## Rational verification of both comparisons

Use independent truncated atanh log series with one-sided rational rounding. Factor out powers of two before computing logs, so the remainder's ratio is at most 1/3. The tail bound for the dyadic method is exactly the inherited certified tail, not an unverified numerical estimate.

```js
const B=10000000n,L=786432n,counts=[95655n,68513n,8777n,850n,29n],
 ts=[B,...counts.map((_,d)=>2n**BigInt(d)*(B+65537n)+L)],rates=[L/3n];
for(const c of counts)rates.push(rates.at(-1)-c);
const Q=10n**12n,QH=10n**40n,ceil=(a,b)=>(a+b-1n)/b;
function bare(a,b){
 let u=a-b,v=a+b,num=u,den=v,r=0n,N=100;
 for(let i=0;i<N;i++){r+=2n*QH*num/(den*BigInt(2*i+1));num*=u*u;den*=v*v;}
 let tail=ceil(2n*QH*num*v*v,den*BigInt(2*N+1)*(v*v-u*u));
 return [r,r+BigInt(N)+tail];
}
let ln2=bare(2n,1n);
function log(a,b){let k=0n;while(a>=2n*b){b*=2n;k++}
 let [l,u]=bare(a,b);return [l+k*ln2[0],u+k*ln2[1]];}
let F=0n,I=0n;for(let i=0;i<counts.length;i++){
 F+=rates[i]*(ts[i+1]-ts[i]);I+=rates[i]*log(ts[i+1],ts[i])[1];}
let last=rates.at(-1),h=116640000000n,Hnum=last*ts.at(-1)+L*h-F;
let low=229954486143n*QH/Q,extra=ceil(QH,3n*B)+ceil(11n*QH,3n*(B+1n));
let cut=low+extra+ceil(I+last*log(Hnum,last*ts.at(-1))[1],3n*L);
if(ln2[0]-cut<372n*10n**31n)throw Error("cutoff");
const X=9n*2n**53n,mid=ceil(I+last*log(X,ts.at(-1))[1],3n*L);
let sum=0n,wn=937n,wd=1872n;
for(let k=53;k<=300;k++){
 const p2=2n**BigInt(k),p3=3n**BigInt(k);
 let H=2n**BigInt(k-1),comb=1n,best=null;
 for(let s=1;s<=k;s++){
  H-=comb;let v=wd*(18n*3n**BigInt(s)+p3/p2)+9n*wn*H;
  if(best===null||v<best)best=v;comb=comb*BigInt(k-s)/BigInt(s);
 }
 let den=27n*p2*wd;sum+=ceil(Q*(best+wd*BigInt(k)),den);
}
if(sum!==943544733552n)throw Error("shell replay");
const tail=17200630971n;
let total=low+extra+mid+(sum+tail)*QH/Q;
if(3n*ln2[0]-total<384n*10n**35n)throw Error("all-order window");
console.log({finiteSlack:(ln2[0]-cut).toString(),allOrderSlack:(3n*ln2[0]-total).toString()});
```

## Research transfer

The central change is that the old asymptotic 3/32 and deeper-fiber screen are reinterpreted as a *height-dependent weighted packing*, not as an asymptotic density used at small heights. Relative cutoff thresholds preserve the true marked representative above B, and a different observer controls the far tail. The old [figurate reciprocal ladder](https://github.com/eliottcassidy2000/math/commit/03002749c556a00063137c8e81439723694b96f6) explains why reciprocal weights not just cardinalities are the quantity to price; [Rule 30 clock fiber packing gauges](https://github.com/eliottcassidy2000/math/commit/e6b8bff20bd9a5f2a39db90f3d6b3af262770579) separate occupied representatives from their presentation width; the [apex Paley/Hurwitz local-defect packing](https://github.com/eliottcassidy2000/math/commit/db8ca7176d2d1600234a69d1135b1ab6d4fec428) motivates keeping a marked collision exclusion instead of merely multiplying density estimates. The exact proof relies on the explicit affine carry, modulus and orbit injectivity, not on any analogy.
