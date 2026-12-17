# A shared-root read kills every length-68 landing-13 tape on the principal 5/13 ray

Apply [Euclid's complete length-68 formal ledger](https://github.com/eliottcassidy2000/math/blob/dec7a94aa2b196d5cf44dbb82f1b461ca4ba25d6/research/collatz-landing13-square-source-through-67-seven-formal-68-candidates.md) to the [principal 5/13 marked Pell ray](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md), with exponent 203925+(H/8192)j. This enlarged exponent class contains both published depth-64 shared-join subfamilies. **All seven remaining tapes fail on that ray, as do all 25 formal length-68 tapes.** Therefore there is no smaller fresh square source at landing 13 through length 68 on this ray. There is no need to solve 25 separate norm equations. The ordinary smaller rivals at the length-71 overlaps are unaffected. Other 5/13 norm representatives are not evaluated here.

For the seven tapes, the two stationary seed reads x=11 mod 13 and x=0 mod 97 suffice. For all 25, use **x=3 mod 7, x=8 mod 11, x=11 mod 47**. At each prime these are the seed residues on the entire enlarged exponent class, not an extra restriction on it. Applying the tape's affine map to that *same seed* gives a nonsquare at some chosen prime for every tape.

Among odd primes from **7 through 199**, allowing also nonstationary primes if every visited seed gives a nonsquare endpoint, the exact (cardinality, cap) frontier for all 25 is **(5,37), (4,43), (3,47)**. For the seven survivors it is **(4,17), (3,41), (2,97)**. These are finite prime-read optima in the stated interval; they do not rule out using 2, 3, 5, larger primes or prime powers differently.

## Replay

The affine endpoints are transcribed in ledger order as (A,C,Q) with endpoint (Ax+C)/Q. The seven entries are zero-based indices 4, 6, 13, 19, 22, 23, 24. All Q have prime factors only 2 and 3. At an odd prime p≥7 the same Pell point gives β=Y/80 and x=(8192β²−44143)/27875. Regenerate the finite p-orbit with the marked unit stride; a prime covers a tape only if its endpoint is a nonsquare on every visited residue. Search subsets of the resulting masks, branching on an uncovered tape.

```js
const mod=(x,m)=>(x%m+m)%m;
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}


const rows=[["5809396217645201671323648","-742050731949977863249920","8067243230688143219761152"],["5809396217645201671323648","-754989671924488091787264","8067243230688143219761152"],["5809396217645201671323648","-758224406918115648921600","8067243230688143219761152"],["5809396217645201671323648","-759841774414929427488768","8067243230688143219761152"],["5809396217645201671323648","-762267825660150095339520","8067243230688143219761152"],["5809396217645201671323648","-765906902527981097115648","8067243230688143219761152"],["5809396217645201671323648","-771365517829727599779840","8067243230688143219761152"],["5809396217645201671323648","-779553440782347353776128","8067243230688143219761152"],["5809396217645201671323648","-791835325211276984770560","8067243230688143219761152"],["5809396217645201671323648","-810258151854671431262208","8067243230688143219761152"],["5809396217645201671323648","-837892391819763100999680","8067243230688143219761152"],["5809396217645201671323648","-879343751767400605605888","8067243230688143219761152"],["5809396217645201671323648","-941520791688856862515200","8067243230688143219761152"],["5809396217645201671323648","-1034786351571041247879168","8067243230688143219761152"],["5809396217645201671323648","-1174684691394317825925120","8067243230688143219761152"],["5809396217645201671323648","-1384532201129232692994048","8067243230688143219761152"],["5809396217645201671323648","-1699303465731604993597440","8067243230688143219761152"],["5809396217645201671323648","-2171460362635163444502528","8067243230688143219761152"],["5809396217645201671323648","-2879695707990501120860160","8067243230688143219761152"],["5809396217645201671323648","-3942048726023507635396608","8067243230688143219761152"],["5809396217645201671323648","-5535578253073017407201280","8067243230688143219761152"],["5809396217645201671323648","-7925872543647282064908288","8067243230688143219761152"],["5809396217645201671323648","-27645800440884965490991104","24201729692064429659283456"],["5809396217645201671323648","-761459141911743206055936","8067243230688143219761152"],["5809396217645201671323648","-735581261962722748981248","8067243230688143219761152"]].map(a=>a.map(BigInt));
const seven=[4,6,13,19,22,23,24];
const D=125995n,H=15290200741155840000000n,U=unit(D),P=[18008697289626458961461397250n,50734763773610780517650785n];
function zp(x,e,p){let a=1n;for(x=mod(x,p);e;e>>=1n,x=x*x%p)if(e&1n)a=a*x%p;return a;}
const R=[];
for(let q=7;q<=199;q++){
 if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(j=>q%j===0))continue;
 const p=BigInt(q),A=mul(P,pow(U,203925n,D,p),D,p),B=pow(U,H/8192n,D,p);
 const i=zp(80n,p-2n,p),j=zp(27875n,p-2n,p);
 let w=A,X=new Set();
 do{const beta=w[1]*i%p;X.add(mod((8192n*beta*beta-44143n)*j,p));w=mul(w,B,D,p);}
 while(w.join()!==A.join());
 const hit=rows.map(([a,b,d])=>[...X].every(x=>zp((a*x+b)*zp(d,p-2n,p),(p-1n)/2n,p)===p-1n));
 R.push({q,X,hit});
}
for(const [p,x] of [[7,3],[11,8],[13,11],[47,11],[97,0]])
 if([...R.find(o=>o.q===p).X].map(Number).join()!==String(x))throw Error("stationary read");
function test(S,B){return S.every(i=>R.some(({q,hit})=>B.includes(q)&&hit[i]));}
const all=rows.map((_,i)=>i);
if(!test(seven,[13,97])||!test(all,[7,11,47]))throw Error("named banks");
function opt(S,cap){
 const full=(1<<S.length)-1,M=R.filter(a=>a.q<=cap).map(({hit})=>S.reduce((m,j,i)=>m|(Number(hit[j])<<i),0));
 let best=100;
 function dfs(done,k){if(done===full){best=Math.min(best,k);return;}if(k>=best)return;
  const bit=(full^done)&-(full^done);
  for(const v of M)if(v&bit)dfs(done|v,k+1);
 }dfs(0,0);return best;
}
if([31,37,41,43,47,199].map(q=>opt(all,q)).join()!=="100,5,5,4,3,3"||
   [13,17,37,41,89,97,199].map(q=>opt(seven,q)).join()!=="100,4,4,3,3,2,2")
 throw Error("frontier");
```
