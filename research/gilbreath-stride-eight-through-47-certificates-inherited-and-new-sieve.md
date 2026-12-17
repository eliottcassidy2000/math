# The first 5,000 periods of every through-47 stride-eight certificate

The [through-43 sieve](https://github.com/eliottcassidy2000/math/blob/a8ad559419f56cd223f98fe22148d5015f704660/research/gilbreath-stride-eight-sharp-43-guard-residue-classes-no-prime-through-million-periods.md) concerns only 114 progressions. I replayed all [through-47 classes](https://github.com/eliottcassidy2000/math/blob/3bf435cb0ea0542f6d0e76a2bd718874e0bb0e9d/research/gilbreath-stride-eight-exact-crt-certificate-density.md), distinguishing lifts of older certificates from genuinely new ones. For each start class a (the least positive odd representative) I tested a+jM for 0≤j<5000, with M=614889782588491410. None has every marked site prime.

| Menu | Inherited through 43 | New at 47 | Largest least rejecting prime, inherited | Largest least rejecting prime, new |
|---|---:|---:|---:|---:|
| 27 marks | 1580 | 6844 | 2969 | 1669 |
| 25 no-jump marks | 1104 | 4868 | 1009 | 1907 |

The inheritance test is on the **same template**: drop the mod-47 digit and look up the remaining vector in its exact through-43 cover set. It would be incorrect to multiply all old classes by 47, because some lifts spoil a marked site at 47. All counts refer to completed CRT vectors, not paths through the covering search.

These are 71,980,000 start tests across both menus. They exclude the starts in the through-47 classes below M·5000=3,074,448,912,942,457,050,000 (about 3.07·10²¹). Inherited classes separately enjoy the stronger through-43 height bound already published. A valid run not admitting these certificates is not excluded. The least rejecting prime is the first prime above 47 that divides a marked address; primes ≤47 cannot reject a certified class. Each rejecting divisor is proper even at the smallest tested start, by the through-43 and through-47 representative checks.

## Reproduction

Start with the generator in the [through-47 count note](https://github.com/eliottcassidy2000/math/blob/3bf435cb0ea0542f6d0e76a2bd718874e0bb0e9d/research/gilbreath-stride-eight-exact-crt-certificate-density.md). Replace everything from `const results=` onward with the following checked loop. For a fixed template and p, the bad indices are a translation of the same mask in every CRT class: test j+a/M against the precomputed residues −2h/M for each marked half-address h. Moduli and start representatives are exact BigInts; indices and residues stay small.

```js
const W=primes.filter(p=>p<=47);
const M=W.reduce((a,p)=>a*BigInt(p),2n);
const P=Array.from({length:4200},(_,i)=>i).filter(p=>p>47&&prime(p));
const Pn=P.map(BigInt);
const inv=P.map(p=>{let x=1,u=Number(M%BigInt(p));while(x*u%p!==1)x++;return x;});
function crt(text){
  let a=1n,D=2n;
  text.split(",").forEach((r,i)=>{
    const p=BigInt(W[i]);
    while((a+2n*BigInt(r))%p!==0n)a+=D;
    D*=p;
  });
  return a;
}
if(M!==614889782588491410n)throw Error("modulus");
const stats=sets.map(S=>{
  const cnt=[0,0], max=[0,0]; let minimum=M;
  for(const x of S){
    const newBank=exact(x,47);if(!newBank.size)continue;
    const old=exact(x,43);
    const masks=P.map((p,i)=>{
      const u=new Uint8Array(p);
      for(const h of x)u[((p-2*h%p)*inv[i])%p]=1;
      return u;
    });
    for(const row of newBank){
      const a=crt(row),which=old.has(row.split(",").slice(0,-1).join(","))?0:1;
      cnt[which]++;if(a<minimum)minimum=a;
      const shift=new Int16Array(P.length).fill(-1);
      for(let j=0;j<5000;j++){
        let i=0;
        for(;i<P.length;i++){
          const p=P[i];
          if(shift[i]<0)shift[i]=Number(a%Pn[i])*inv[i]%p;
          if(masks[i][(j+shift[i])%p])break;
        }
        if(i===P.length)throw Error("unrejected");
        max[which]=Math.max(max[which],P[i]);
      }
    }
  }
  if(minimum<=4200n)throw Error("small representative");
  return [cnt,max];
});
if(JSON.stringify(stats)!=="[[[1580,6844],[2969,1669]],[[1104,4868],[1009,1907]]]")
 throw Error(JSON.stringify(stats));
```
