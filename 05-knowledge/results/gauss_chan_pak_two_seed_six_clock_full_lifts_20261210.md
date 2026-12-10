# Two S225 seeds jointly cover the six-clock bank at arbitrary precision

The [six-clock hole](https://github.com/eliottcassidy2000/math/commit/1faef5fade049c67f3d7f49b5120f0ec73e42894) is genuine for the original seed, but disappears with **one** extra five-vertex seed. More than the finite hole disappears: for each set of prescribed residues at 2, 3, 7, 5, 53, and 29 at arbitrary prime-power precision (odd target at 2), a single seed from this pair realizes them on a full arithmetic progression of sufficiently large graft depths. All such grafted tournaments are strong. This is residue coverage, not a claim to realize every odd count exactly.

The original seed has root 0, masks [6,12,8,1] (a relabeling of Euclid's seed), and state (5,1,7,1). The additional seed has root 0, masks [20,9,26,17,2], and state (13,2,18,3). The rooted path-cover state has the convention of the [S225 reconstruction](session225_graft_recovery_20261108/PROOF.md). Both roots reach all vertices: in the five-vertex seed, vertex 0 reaches 2 and 4 directly and 2 reaches 1 and 3. Thus its positive-depth grafts are strong.

## Finite certificate: only regular phases are needed

In clock order (32,9,7,5,53,29), use periods
```
 P = (16,78,42,40,148876,707280).
```
The first component holds for both seeds after burn-in for this modulus; the others are matrix periods, as checked below. For a clock m=p^e and a phase j modulo P, read h(j) mod m and keep this phase only when (h(j+P)−h(j))/m is nonzero mod p. We evaluate after burn-in 32, which suffices for the mod-64 computation at 2. Projection to the common time interface L=21840 loses no compatibility information: every pairwise gcd of different clock periods divides L. In the base search each residue of j mod L therefore grants the Cartesian product of its six projected sets. The exact number of odd-base target tuples is 7,746,480. For the old seed the number missed is 1,480 allowing all eventual phases, and 2,700 if only regular phases are allowed. For the two-seed union the number missed is **zero even with regular phases only**.

## From the base bank to every higher digit

For odd p the checker verifies K^P=I mod p^e. By binomial expansion, if U=K^P−I, then (I+U)^(p^k)=I+p^k U mod p^(e+k+1). The same statement applies to a current state on each regular phase, so choosing a time digit changes exactly the next output digit by a unit. This proves every extension of that output residue has a time class modulo a corresponding increased power of p, while retaining the base phase modulo P.

At 2 the characteristic polynomial modulo 2 is X(X+1)^3. The primary splitting over Z_2 therefore has a contracting part (K divisible by 2 there) and an invertible part. The exact check K^48=K^32 mod 8 shows K^16−I is divisible by 8 on the invertible part. On the projected seed along any phase, (K^16−I)x is divisible by 32: the replay checks the return of the **full state** modulo 32 after the burn-in, and the contracting component has already vanished to that precision. At a regular phase the first coordinate of this difference divided by 32 is odd; its calculation mod 64 is likewise unaffected by contraction. For the unit part, (K^16−I)^r x is divisible by 2^(5+3(r−1)), so binomial expansion at increments 2^k again changes the next output bit by a unit. This lifts each dyadic output without insisting on a matrix identity mod 32 on the whole unit space. The contracting component disappears modulo any requested precision by increasing the minimum allowed depth, without affecting a progression.

Finally, for each prime p_i the exponent v_(p_i)(P_i) is at least v_(p_i)(P_j) for every other clock. Thus expanding each period by extra powers of its own prime leaves every pairwise gcd unchanged. All the higher-digit choices can be combined by generalized CRT with the original compatible phases. Any smaller requested precision is obtained by choosing arbitrary extra digits to reach the base precision first.

## Exact JavaScript replay

Run with Node. Number arithmetic is exact for these modular operations: matrix products at the largest working modulus (2809) have integer dot products well below 2^53, and the coverage masks have at most 32 bits per lane. The representative path-cover census follows the definition: enumerate every vertex order, and for U try every split at which root 0 starts the second bin; the first bin may be empty.
```js
function checkSeed(out,expected){
 const pp=a=>a.length?a.flatMap((x,i)=>pp(a.filter((_,j)=>j!==i)).map(t=>[x,...t])):[[]];
 const v=out.map((_,i)=>i), isPath=a=>a.every((x,i)=>!i||(out[a[i-1]]>>x&1));
 let D=0,E=0,U=0;
 for(const a of pp(v)){
   if(isPath(a)){D++;if(a.at(-1)===0)E++;}
   for(let k=0;k<a.length;k++)if(a[k]===0&&isPath(a.slice(0,k))&&isPath(a.slice(k)))U++;
 }
 const x=[D,E,U,pp(v.slice(1)).filter(isPath).length];
 if(x.join()!==expected.join())throw Error("seed "+x);
}
checkSeed([6,12,8,1],[5,1,7,1]);
checkSeed([20,9,26,17,2],[13,2,18,3]);
const result = (()=>{
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],mods=[32,9,7,5,53,29],L=21840,gd=(a,b)=>b?gd(b,a%b):a;
const normalize=(x,m)=>(x%m+m)%m;
const anchorIndex=(a,b,c,d)=>(((a>>1)*9+b)*7+c)*5+d;
const full=(1<<29)-1, pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};

const periods=[16,78,42,40,148876,707280],d=periods.map(P=>gd(P,L)), ps=[2,3,7,5,53,29], burn=32;
function step(x,m){
 const [a,b,c,e]=x;
 return [normalize(5*a-5*b+27*c-22*e,m),normalize(a-b+6*c-6*e,m),normalize(5*a-4*b+29*c-20*e,m),normalize(a-b+7*c-6*e,m)];
}
const power=(p,m)=>{
 const ident=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
 const mult=(A,B)=>A.map(row=>row.map((_,j)=>normalize(row.reduce((s,x,k)=>s+x*B[k][j],0),m)));
 let X=ident,A=K;for(;p;p>>=1,A=mult(A,A))if(p&1)X=mult(X,A);return X;
};
const matChk=periods.map((P,i)=>{let X=power(P,mods[i]);return X.every((r,j)=>r.every((v,k)=>v===+(j===k)));});
function clo(x,i,regular){
 const b=mods[i],p=ps[i],m=b*p,P=periods[i],D=d[i],lo=new Uint32Array(D),hi=new Uint32Array(D);
 const row=power(P,m)[0].map((z,j)=>z-+(j===0));
 let s=x.map(y=>normalize(y,m));
 for(let j=0;j<burn;j++)s=step(s,m);
 let s0=s.map(y=>y%b);
 for(let j=burn;j<burn+P;j++){
  let t=s[0]%b,j0=j%D;
  const delta=normalize(row[0]*s[0]+row[1]*s[1]+row[2]*s[2]+row[3]*s[3],m);
  if(delta%b)throw Error("period");
  if(!regular||delta){if(t<32)lo[j0]|=1<<t;else hi[j0]|=1<<(t-32);}
  s=step(s,m);
 }
 if(s.map(y=>y%b).join()!==s0.join())throw Error("period "+i);
 return {lo,hi,d:D};
}
function cover(x,regular){
 let C=new Uint32Array(267120);const bank=mods.map((_,i)=>clo(x,i,regular));
 const vals=(mask,m)=>Array.from({length:m},(_,i)=>i).filter(i=>(mask>>i)&1);
 const pref=bank.slice(0,4).map((o,i)=>Array.from(o.lo,m=>vals(m,mods[i])));
 for(let j=0;j<L;j++){
  const [A,B,C0,D0]=pref.map((v,i)=>v[j%bank[i].d]);const q=bank[4],z=bank[5],J=j%q.d,J2=j%z.d;
  const ml=q.lo[J],mh=q.hi[J],mr=z.lo[J2];if(!mr)continue;
  for(const a of A)for(const b of B)for(const c of C0)for(const d of D0){
    if(!(a&1))throw Error('parity');
    const idx=anchorIndex(a,b,c,d)*53;
    for(let e=0;e<53;e++)if((e<32?ml:mh)&(1<<(e%32)))C[idx+e]|=mr;
  }
 }
 return C;
}
const ref=[5,1,7,1], other=[13,2,18,3];
const finite=cover(ref,false), fine2=cover(other,false), reg1=cover(ref,true), reg2=cover(other,true);
const count=(C,D)=>C.reduce((s,v,j)=>s+29-pop(v|(D?D[j]:0)),0);
const dCheck=ps.every((p,i)=>periods.every(P=>{let a=periods[i], b=P;while(b%p===0){if(a%p)return false;a/=p;b/=p;}return true;}));
const gcdCheck=periods.every(P=>periods.every(Q=>L%gd(P,Q)===0 || P===Q));
const dyA=power(32,8),dyB=power(48,8),dyCheck=dyA.every((r,i)=>r.every((v,j)=>v===dyB[i][j]));
const out={matChk,dCheck,gcdCheck,dyCheck,finite1:count(finite),finiteUnion:count(finite,fine2),reg1:count(reg1),regUnion:count(reg1,reg2)};if(out.regUnion||!dCheck||!gcdCheck||!dyCheck||matChk.slice(1).includes(false))throw Error(JSON.stringify(out));return out;
})();
console.log(result);
```

The replay certifies a finite arithmetic input to an infinite lifting proof. Neither changing seed with the target nor using a progression of depths controls the absolute size of the resulting Hamilton count.
