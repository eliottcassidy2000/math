# One positional checksum detects all four-fault blind spots

Take odd m≥3 and N=2^m−1. Write every named edge uniquely as e=(x,x+2^i) modulo N using the positive step of its layer. Add the single checksum C_q=Σ_e x·report(e) mod q, where q>1 divides N, to the endpoint XOR and the signed layer-weighted checksum modulo N+2. Then **all patterns of exactly four distinct ±1 faults are detected if and only if ord_q(2)=m**.

This brings geometric location into the two-register test: the first registers forget where an edge starts within its layer, whereas C_q reads its starting address. For m=9 the checksum can use q=73 instead of 511; q=7 fails. For m=11 either q=23 or 89 works instead of 2047; 23 is the least divisor that works. This is sharp within this one-checksum divisor family, not an unrestricted minimum on checksum alphabet size.

## Proof

Use the [exact four-fault classification](https://github.com/eliottcassidy2000/math/blob/4032f50eef35699109b074a735854db7a18cdbae/research/mersenne-marked-pair-syndrome-four-fault-classification.md).

* On a commuting parallelogram with positive edge steps A and B, the positive starts for the two A-edges differ by B and those for the two B-edges differ by A. Fault signs oppose within each layer, so the change in C_q is ±A±B. Since the order of 2 modulo q divides odd m, no power of 2 is −1 mod q. Hence only equality of distinct layer powers can cause a miss. This happens exactly when the order is smaller than m: take layers 0 and ord_q(2), and choose signs giving A−B. In the full classification it leaves exactly two signings for every support whose layer indices coincide modulo ord_q(2), and none for the other commuting supports.

* For a carry quadrangle take A=2^a, with short steps A,A,2A and long step 4A. The two A-faults have positive signs, the other two negative, up to simultaneous reversal. Indeed the layer weights w_i=(−2)^i are cyclic modulo N+2 and satisfy 2w_a−w_(a+1)−w_(a+2)=0; the classification guarantees uniqueness up to sign. Let x be the start of the short path; the long edge's positive start is also x. If 2A comes first, middle, or last, the change in C_q is respectively 5A, 2A, or −A, up to overall sign. The formulas use residues and remain correct across the physical seam and across the exponent wrap. Neither 2 nor 5 divides N: a factor 5 would require m a multiple of 4. Thus all three changes are units modulo every q in the family.

All these four-fault changes are translation-invariant because their signed faults sum to zero. That invariance does not extend to the three-fault aliases: the old registers miss an entire progression with all three signs equal, and the positional read on {x,x+A,x+2A} is ±(3x+A). Since 3 is a unit modulo N for odd m, exactly N/q translates of each layer's positive-step progression still pass. Thus the result detects exactly four distinct faults, not every fault pattern of weight at most four. An additional quadratic start checksum modulo q catches the remaining three-fault aliases: at 3x+A=0 it changes by ±(2x²+(x+A)²)=±2A²/3, a unit.

## Replay

Enumerates rooted, oriented quadrangles and all sign choices through m=11, then checks every nontrivial divisor. The two old checks left 240, 560, 1008, 1584, 2288 rooted-oriented signed quadrangles, respectively. At m=9, q=7 left 144 rooted-oriented aliases; q=73 left none. Each physical signed quadrangle is represented eight times across the roots and directions when all translated roots are used, so the code's rooted counts differ from the total physical census by factor N/8.

```js
const mod=(x,n)=>((x%n)+n)%n;const totals=[];
for(const m of [3,5,7,9,11]){
 const N=2**m-1,M=N+2,A=Array.from({length:m},(_,i)=>2**i),D=[...A,...A.map(x=>-x)];const layer=new Map();
 A.forEach((a,i)=>{layer.set(a,[i,1]);layer.set(N-a,[i,-1]);});
 const ord=q=>{let x=2%q,k=1;while(x!==1){x=2*x%q;k++;}return k;};
 const div=Array.from({length:N-1},(_,i)=>i+2).filter(q=>N%q===0), hits=Object.fromEntries(div.map(q=>[q,0]));let invisible=0;
 for(const a of D)for(const b of D)for(const c of D){
  const p=[0,mod(a,N),mod(a+b,N),mod(a+b+c,N)];
  if(new Set(p).size!==4)continue;
  const f=p.map((x,j)=>{const [i,s]=layer.get(mod(p[(j+1)%4]-x,N))??[];return [(-2)**i,s===1?x:p[(j+1)%4]];});
  if(f.some(z=>!Number.isFinite(z[0])))continue;
  for(let z=0;z<16;z++){
   let w=0,s=0;for(let j=0;j<4;j++){const e=(z>>j&1)?1:-1;w+=e*f[j][0];s+=e*f[j][1];}
   if(mod(w,M)!==0)continue;
   invisible++;for(const q of div)if(mod(s,q)===0)hits[q]++;
  }
 }
 for(const q of div)if((hits[q]===0)!==(ord(q)===m))throw Error('order test failed');
 if(invisible!==16*m*(m+2))throw Error('four-fault census failed');
 totals.push([m,invisible,div.map(q=>[q,hits[q]])]);
}
console.log(JSON.stringify(totals));
```
