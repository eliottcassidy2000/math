# Sharp 32-step square rival at the terminal odd square-shift landing

Under the [terminal-odd square-shift conditions](https://github.com/eliottcassidy2000/math/blob/63cb06c198ca178990bfc0a10e900feb544594e5/research/collatz-terminal-odd-double-square-mixed-arm-exclusion.md), a fresh smaller square rival exists first at **32 shortcuts** among all even initial odd-run lengths k≤100 and all cooling lengths. It is attained on infinitely many lifts of k=14 and t=8. This extends the [30-step exclusion](https://github.com/eliottcassidy2000/math/blob/caf5bbfce74a5a77aee7198cf740d1a702154b53/research/heraclitus-collatz-terminal-odd-double-square-through-thirty.md). The mark is n+1 square, not a raw square chord n+y; compare the [distinct 14-odd, two-halving, 22-step chord theorem](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md).

## Pruning and the two surviving norms

In shifted height Y=y+1 the odd inverse O is 2Y/3 and the even inverse E is 2Y−1. Move E to the end: the adjacent exchange decreases the endpoint by 1/3, and remaining maps have positive slope. For h steps and b even inverses the relaxed lower bound is 2^h Y/3^(h−b)−(2^b−1). Compare with n+1 using n=2^k v²−1 and Y=(3^k v²+2^t−1)/2^t. The difference is affine in v²; nonnegative slope and value at v²=1 rule out (h,b) on every lift. Keep the maximum allowed b over future h so branches are not pruned at the wrong length. This visits 68,380 nodes instead of 16,105,024 with the early budget off.

For a reverse prefix with parameters (H,F,c), its value is (Hy−c)/F. A fresh arm starts odd: the original edge was even. Odd t is excluded because the terminal height is then 1 mod 3 and has no odd predecessor. Initial square shift implies t≥3, and any live cooling has t<k. The code retains the ternary integrality constraint after each move, then tests exact affine height and the odd unit mod 8, after requiring the trailing even inverse count to be even. At a possible square endpoint the equation is F·2^t w²=H·3^k v²−H−c2^t; divide out the common integer factor before the modular tests. Ninety-five words pass affine height and prefix constraints, twelve also pass the dyadic test, and only two survive the modular bank. Both are at (k,t)=(14,8). With X=4096v and Y=27w:
```
31 steps: X²−2Y²=4734.
32 steps: X²−3Y²=5949.
```

## The two Pell decisions

For length 31, reduce a positive solution by powers of 3+2√2 into [√4734,(3+2√2)√4734), so 0≤Y<2√4734. Exact search leaves (72,15) and (156,99); the latter is the unit times (72,−15). In both rays from (72,±15), X mod 8 alternates 0 and 4, so 4096|X requires even exponent. After dividing the coordinates by 3 the initial residues mod 3 are (0,±2); the unit exchanges those positions up to sign. Thus 27|Y requires odd exponent, contradiction.

At length 32 the reverse word is `OEOEOOEEEOOEOOEOOEOOEOOEOOOOOOEO`. Take
```
X+Y√3=(96−33√3)(2+√3)^j,    j≡2659184 mod 28311552,    j≥2659184.
```
Modulo 27·2^21 the state is (12963840,8996319), with period step the identity. Hence v=X/4096 and w=Y/27 are integers, and 3^14 v²≡257 mod512 gives exactly eight halvings and an odd landing. The norm verifies the endpoint equation; endpoint integrality guarantees each previous odd division, since multiplication by 2 and subtraction of a multiple of the existing denominator cannot repair a failed 3-adic divisibility. Positive legal inverses stay positive. The original y exceeds n; the affine rival-minus-seed has negative slope and intercept. Both square marks are therefore on the same pre-drop lift, and the unit gives infinitely many distinct lifts.

## Transfers

- [Pell trace vetoes](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/overnight_norm_and_selector_20261207/TRACE-NORMS.md): both reads need one exponent. Separate mod-8 and mod-3 local passes cannot be combined at length 31.
- [Odd-square Collatz triangles](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/odd_square_20260921_edges.md): preserve legality of the named edge before using a norm dictionary.
- [Lattice classes and repunit clocks](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/05-knowledge/results/lattices_modular_repunits_20261021.md): the unit stride must preserve both marked divisibilities, not just its norm.

## Standalone replay
```js
function mod(x,p){return (x%p+p)%p;}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
const P2=Array.from({length:540},(_,i)=>2n**BigInt(i)),P3=Array.from({length:540},(_,i)=>3n**BigInt(i));
const MOD=[64,81,125,49,121,169,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,197,1021,3481,29929].map(m=>[BigInt(m),[...new Set(Array.from({length:m},(_,i)=>i*i%m))]]);
function test(a,b,n){
 let g=gcd(gcd(a,b),n);a/=g;b/=g;n/=g;
 for(const [M,S] of MOD){const m=Number(M),A=Number(mod(a,M)),B=Number(mod(b,M)),N=Number(mod(n,M));const Q=new Set(S.map(s=>A*s%m));if(!S.some(s=>Q.has((B*s+N)%m)))return String(M);}
 return "";
}
function run(K,L){
let counts={eligible:0,visit:0,heightCandidate:0,dyadic:0,pruned:0,residue:0},out=[],blocked={};
for(let k=2;k<=K;k+=2)for(let t=4;t<k;t+=2){
 const A=P3[k],T=P2[t],E=P2[k];
 if(A<T*E&&A-T*E+T-1n<0n)continue;
 counts.eligible++;
 // Upper envelope of all final E budgets still height-eligible at each allowed length.
 const budget=[];
 for(let h=0;h<=L;h++){
  let b=-1;
  for(let e=0;e<=h;e++){
   const S=P2[h]*A-E*T*P3[h-e],I=P2[h]*(T-1n)-(P2[e]-1n)*T*P3[h-e];
   if(S<0n||S+I<0n)b=e;
  }
  budget.push(b);
 }
 const remaining=budget.map((_,i)=>Math.max(...budget.slice(i)));
 function go(h,e,tail,c,word){
   counts.visit++;
   if(e>remaining[h]){counts.pruned++;return;}
   const o=h-e,H=P2[h],D=P3[o],N=H+c*T;
   let j=Math.min(o,k);if(N%P3[j]){counts.residue++;return;}
   if(o>k){
    let d=N/P3[k],v=0;while(v<o-k&&d%3n===0n){d/=3n;v++;}
    if(v<o-k&&(v%2||mod(d*P2[h],3n)!==1n)){counts.residue++;return;}
   }
   if(e<=budget[h]&&tail%2===0){
    const slope=H*A-D*T*E,off=D*T-N;
    if(slope<0n||slope+off<0n){
      counts.heightCandidate++;
      if([1n,3n,5n,7n].some(y=>mod((H*y-c)/P2[tail]-D,8n)===0n)){
        counts.dyadic++;
        const veto=test(H*A,D*T,N);
        if(!veto)out.push([k,t,word,String(H*A),String(D*T),String(N)]);
        else blocked[veto]=(blocked[veto]??0)+1;
      }
    }
   }
   if(h<L){
    go(h+1,e+1,tail+1,2n*c,word+"E");
    go(h+1,e,0,2n*c+D,word+"O");
   }
 }
 if(remaining[1]>=0)go(1,0,0,1n,"O");
}
return {counts,out,blocked};
}
function mod(a,b){return (a%b+b)%b;}function eg(a,b){if(!b)return[a,1n,0n];const [g,x,y]=eg(b,a%b);return[g,y,x-a/b*y];}
function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}
function unit(D){const d=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,b=1n,c=0n,e=0n,f=1n;for(;;){
 const a=(P+d)/Q;[b,c]=[a*b+c,b];[e,f]=[a*e+f,e];if(b*b-D*e*e===1n)return [b,e];P=a*Q-P;Q=(D-P*P)/Q;
}}
function phaseLift(z,U,D,p,k,test){
 let t=1n,H=[0n],out=[];
 for(let i=1;i<=k;i++){
  const m=p**BigInt(i);let n=t;
  const T=pm(U,t,D,m);
  let W=T;while(W[0]!==1n||W[1]!==0n){W=mm(W,T,D,m);n+=t;}
  const J=[];
  for(const j of H){
    let P=mm(z,pm(U,j,D,m),D,m);for(let a=j;a<n;a+=t){if(test(P,m,i))J.push(a);P=mm(P,T,D,m);}
  }
  H=J;t=n;out.push([i,String(t),H.length]);
  if(!H.length)break;
 }
 return [t,H,out];
}

const x=run(100,32);
if(x.counts.visit!==68380||x.counts.heightCandidate!==95||x.counts.dyadic!==12||x.out.length!==2)throw Error("census");
const [a,b]=x.out;
if(a[0]!==14||a[1]!==8||a[2].length!==31||b[0]!==14||b[1]!==8||b[2]!=="OEOEOOEEEOOEOOEOOEOOEOOEOOOOOOEO")throw Error("address");
if(String(a.slice(3))!=="10271347716390912,892616806656,2898249631488"||String(b.slice(3))!=="20542695432781824,2677850419968,7284193940736")throw Error("norm coefficients");
let list=[];
for(let Y=0n;Y<=137n;Y++){
 const X=BigInt(Math.floor(Math.sqrt(Number(4734n+2n*Y*Y))));
 if(X*X-2n*Y*Y===4734n)list.push(String(X)+","+String(Y));
}
if(String(list)!=="72,15,156,99")throw Error("Pell reduction");
const M=27n*2n**21n,U=[2n,1n],D=3n,z=[96n,mod(-33n,M)];
if(96n**2n-3n*33n**2n!==5949n)throw Error("norm");
const [X,Y]=mm(z,pm(U,2659184n,D,M),D,M);
if(X!==12963840n||Y!==8996319n||Y%27n||X%4096n||3n**14n*(X/4096n)**2n%512n!==257n)throw Error("mark");
if(String(pm(U,28311552n,D,M))!=="1,0")throw Error("period");
console.log("sharp 32 in the stated terminal square-shift range");
```
