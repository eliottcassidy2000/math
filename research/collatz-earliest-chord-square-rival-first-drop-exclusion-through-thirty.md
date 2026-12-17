# The earliest two-square Collatz rays have no square first drop through step 30

The earliest pre-drop square chord on the triple-free corridor occurs for the forward word 1101. The [sharp thirteen-inverse Pell classification](https://github.com/eliottcassidy2000/math/blob/87d5be6bdcb0012e742703dd9e352c17516dd61f/research/collatz-earliest-no111-chord-sharp-thirteen-square-rival.md) shows that this chord can coexist with a smaller square rival. It has two rays. This note closes a third mark: **on neither ray can the first strict drop be a square at any forward step through 30**. The argument does not assert that the first drop always occurs by 30. It does not exclude a square drop when using a longer rival not on the named Pell rays.

## Two separate clocks

In the chord model the seed is n=(16q²−23)/43, with chord root q≡±17 mod 43; thus n≡11 mod 16. The two square-rival rays are
```
X+Y√86 = (404±27√86)(10405+1122√86)^e,
q=X/128,     rival=(Y/27)²,
e=63 mod 288 on the plus ray, 225 mod 288 on the minus ray.
```
The verified first positive representatives on these rays already have n>3^30, and the positive embeddings grow along each ray. For any word of length i≤30 having t odd shortcuts, the iterate is (3^t n+C)/2^i, with 0≤C≤3^i−2^i. Therefore the location of the first drop is exactly the first prefix with 3^t<2^i. This step is sharp on these rays because the positive affine carry is then too small to reverse a strict coefficient comparison.

To generate every prospective drop word, start from n≡11 mod 16 at order four. Each parity extension selects one of the two residue lifts. At order i the residue r must satisfy q²≡(43r+23)/16 mod 2^(i−4). This dyadic square test retains exactly the candidates allowed by the forward chord modulo powers of two, without even requiring the full Pell orbit yet. Stop at the first contracting prefix. This gives **32,603** possible first-drop words through depth 30, before consulting any odd-prime veto.

For each such word, the drop is
```
(16·3^t q² + 43C − 23·3^t)/(43·2^i).
```
Now keep the actual Pell exponent phase, not just the norm equation. At each odd prime p≠43, follow the entire cycle of the appropriate base ray under the unit raised to 288; its X-values give all q residues after division by 128. For each word there is a prime from the following short list at which the resulting drop is a nonsquare throughout the ray:
```
3, 5, 7, 11, 17, 23, 31, 37, 47, 97, 179, 193, 359, 431, 769.
```
The same prime works on both rays. In fact their X-residue sets coincide: conjugation changes the exponent's sign and interchanges 63 and 225 modulo 288. For example, the first possible drop beyond the immediate cases, at step 12 along 110110111000, fails at **11** on both rays. This extends the [exact first-drop 5/7 split](https://github.com/eliottcassidy2000/math/blob/32c1a3393638a4069af6090490ac3b9f0d1d7c9d/research/littlewood-collatz-earliest-double-square-dyadic-surjectivity-and-first-drop.md) to every possible later drop through 30. It is a different mark from [the forbidden chords and differences at the meeting](https://github.com/eliottcassidy2000/math/blob/1ade110e20ea512a2c0a1187629637c5ffce1163/research/collatz-earliest-no111-two-square-rail-four-extra-marks-veto.md).

This uses the [Zeckendorf signed-section ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md) as a methodological comparison: an odd-prime veto must apply to the same marked integer that carries the two existing squares. It cannot simply choose a new residue satisfying another marginal constraint.

## Exact replay

Every run is integer arithmetic. The finite dyadic step is a necessary filter; the odd-prime cycles are complete in both directions because multiplication by the norm-one unit is invertible. No joint prime search or assumption about the distribution of Pell heights is used.

```js
const m=(a,b)=>(a%b+b)%b;
function inv(a,M){let x=0n,y=1n,u=M,v=m(a,M);while(v){let q=u/v;[x,y]=[y,x-q*y];[u,v]=[v,u-q*v];}return m(x,M);}
function pow(a,j){return a**BigInt(j);}
function sig(M,sg,e){let K=[10405n%M,1122n%M],mul=([a,b],[c,d])=>[m(a*c+86n*b*d,M),m(a*d+b*c,M)],p=(x,e)=>{let u=[1n,0n];for(;e;e>>=1){if(e&1)u=mul(u,x);x=mul(x,x);}return u;};return {start:mul([404n%M,m(27n*BigInt(sg),M)],p(K,e)),step:p(K,288),mul};}
function run(L){
 const P=Array.from({length:L+1},(_,i)=>pow(3n,i)),T=Array.from({length:L+1},(_,i)=>pow(2n,i)),words=[];
 function root(n,e){if(!n)return true;let v=0;while(!(n&1n)){n/=2n;v++;}
   return !(v&1)&&n%T[Math.min(3,e-v)]===1n;}
 function go(i,r,u,t,c,w){
   if(P[t]<T[i]){words.push([i,t,c,w]);return;}
   if(i===L)return;
   for(let b=0;b<2;b++){let f=Number(u&1n)!==b,x=u+(f?P[t]:0n),v=r+(f?T[i]:0n),z=(43n*v+23n)/16n;
     if(!root(m(z,T[i-3]),i-3))continue;
     go(i+1,v,b?(3n*x+1n)/2n:x/2n,t+b,b?3n*c+T[i]:c,w+b);
   }
 }
 go(4,11n,20n,3,23n,"1101");
 const primes=[];for(let p=3;p<1000;p+=2)if(p!==43&&!primes.concat(43).some(j=>p%j===0&&j!==p))primes.push(p);
 const bank=primes.map(p=>{
  const M=BigInt(p),S=new Set(Array.from({length:p},(_,j)=>j*j%p));
  const sets=[];for(const [g,e] of [[1,63],[-1,225]]){
    const {start,step,mul}=sig(M,g,e);let x=start,z=new Set;do{z.add(Number(m(x[0]*x[0],M)));x=mul(x,step);}while(x.join()!==start.join());sets.push([...z]);}
  return {p,M,S,sets};
 }).sort((a,b)=>a.sets[0].length-b.sets[0].length||a.p-b.p);
 const hist={},used=new Set,survive=[];
 for(const [i,t,c,w] of words){const Q=16n*P[t],R=43n*c-23n*P[t],V=43n*T[i],row=[];
  hist[i]=(hist[i]??0)+1;
  for(const g of [0,1]){
    let hit=bank.find(({p,M,S,sets})=>{let f=inv(V*128n*128n,M),a=Number(m(Q*f,M)),b=Number(m(R*128n*128n*f,M));
      return !sets[g].some(z=>S.has((a*z+b)%p));});if(hit)used.add(hit.p);row.push(hit?.p??null);
  }
  if(row.includes(null))survive.push([i,w,row]);
 }
 return {L,count:words.length,hist,used:[...used].sort((a,b)=>a-b),survive};
}
const r=run(30);
if(r.count!==32603||r.survive.length||r.used.join()!=="3,5,7,11,17,23,31,37,47,97,179,193,359,431,769")throw Error("census");
console.log(r);
```
