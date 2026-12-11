# Mixed Rule 30 pivot banks: duplicate levels can realize a full but biased cube

[The common odometer](https://github.com/eliottcassidy2000/math/commit/be9f2f7e9b85655543912e4bb276384c77cf262d) makes a selected first-doubling pivot at each distinct level an independent fair bit. This condition is sufficient but **not necessary for full support**. On the single-seed clocks, the two level-3 pivots (left site 400, right site 6, zero-based) jointly realize all four outcomes. The full cube still fits in four probes with the bank (left level 0, left and right level 3, left level 4). At uniform time its sixteen output words occur either once or three times per 32 stages. In contrast **no bank among the first five levels that uses a duplicate level is simultaneously full and fair**.

At level j either pivot has form t_j XOR a function of the strictly lower bits, so the XOR of the two readings ignores t_j and measures a constraint on the lower phase. For every mixed bank, pick one reference per represented level. For given requested reference bits, reconstruct the time bits at represented levels successively once the missing lower time bits have been specified. The duplicate readings must then match their lower-phase XOR constraints. Thus their joint fiber count equals the exact number of free-phase assignments passing these constraints. This gives a direct phase census without enumerating full stage states beyond the largest period. In particular the necessary prefix inequality is that at most j+1 independent fair reads can come from levels 0 through j, and adding later pivots cannot repair biased marginals.

The following exact replay starts after the left prefix reaches a cycle, verifies one whole period by state equality, then checks every mixed subset of the first ten pivots. The first five paired XOR words are 0, 11, 1111, 00010010, and 1111111110100110, over their lower phases in natural order. The first three give deterministic duplicate readings; the last two give full but biased pair supports, with equality probabilities 3/4 and 1/4. Among banks with at least one duplicate level, counts of full-support banks by size are 2, 11, 8 at sizes 2, 3, 4, respectively, and zero at every other size. This is strictly a finite-prefix theorem, not a claim that every later duplicated pair is biased.

```js
const W=87868n, M=(1n<<W)-1n, base=262144;
let l=1n,r=1n;const L=[],R=[];
for(let t=0;t<base+32;t++){
  if(t>=base){L.push(l);R.push(r);}
  l=((l<<2n)^((l<<1n)|l))&M;
  r=(r^((r<<1n)|(r<<2n)))&M;
}
if(l!==L[0]||((r^R[0])&255n)!==0n)throw Error("nonreturn");
const A=[3,8,29,400,87867], V=[1,3,4,6,7];
for(let j=0;j<5;j++)for(const [rows,sites] of [[L,A],[R,V]]){
 let e=0n; for(let t=0;t<32;t++)e|=rows[t]^rows[(t+(1<<j))%32];
 const bit=1n<<BigInt(sites[j]);
 if(!(e&bit)||(e&(bit-1n)))throw Error("first pivot");
}
const data=L.map((x,t)=>A.flatMap((a,j)=>[
  Number(x>>BigInt(a)&1n),Number(R[t]>>BigInt(V[j])&1n)]));
function hist(cs){let h=new Map();for(const row of data){
  let w=cs.map(c=>row[c]).join("");h.set(w,(h.get(w)||0)+1);
}return h;}
const xor=A.map((_,j)=>data.slice(0,1<<j).map(row=>row[2*j]^row[2*j+1]).join(""));
if(xor.join()!=="0,11,1111,00010010,1111111110100110")throw Error(xor);
const tally=Array(11).fill(0);
for(let b=1;b<1024;b++){
 if(!((b&(b>>1))&0b0101010101))continue;
 const cs=data[0].map((_,i)=>i).filter(i=>b>>i&1),h=hist(cs);
 if(h.size!==2**cs.length)continue;
 if(new Set(h.values()).size===1)throw Error("fair duplicate");
 tally[cs.length]++;
}
if(tally.join()!=="0,0,2,11,8,0,0,0,0,0,0")throw Error(tally);
const ex=hist([0,6,7,8]);if(ex.size!==16||[...ex.values()].some(n=>n!==1&&n!==3))throw Error("example");
```
