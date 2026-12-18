# Reflect the first Gilbreath fold to certify both directions of a terminal change

On the leading prime prefix, from the true terminal prime 13 through 139,999, **no integer terminal replacement** preserves the full difference triangle mod 8 and all mixed-parity comparison marks while changing the apex. The replacement is allowed to be smaller, larger, composite, unordered or even negative. Only the terminal label changes. This extends the [one-sided rigid-gate calculation](https://github.com/eliottcassidy2000/math/blob/b91006b4dced5e87758606c4be82494bad4d5b5a/research/cauchy-gilbreath-first-rigid-gate-mod8-terminal-alias-cutoff.md). It does not make an assertion about another prime prefix or an interior window.

## Quotient the two terminal addresses by a reflection

Let q be the true penultimate prime, p the true last prime, and g=p−q. The first moving comparison maps x to |x−q|. The input residue requires x≡p (mod 8), so x is odd, and the first comparison is between two odd entries and therefore carries no mixed-parity mark. All subsequent values and marks are the same for x and its reflection 2q−x, literally and not just modulo 8. However the initial residue is the same on the two sides only if 2g≡0 (mod 8). Explicitly, the canonical representative c=q+|x−q| is always ≥q. If x<q, then the matching first output residue requires |x−q|≡g (mod 8), while x≡p implies |x−q|≡−g (mod 8). Thus x<q is possible only if g≡0 (mod 4), and then its canonical c has precisely the correct input residue. Conversely every passing canonical c>q has one additional reflected passing label if 4 divides g.

This is the same affine involution a↦M−a as the [odd-square reflection-edge ledger](https://github.com/eliottcassidy2000/math/blob/38cf2b8f9a7beb4531c1c0e93364fe8dae63382a/research/heraclitus-pythagorean-prime-reflection-shell-selberg-packet-decoder.md), but M=2q here, with no restriction that M be square. The new point is to test when the reflection preserves the residue of the *unfolded input*, not assume that identical folded data implies that.

At the checked inputs the final moving value before the last comparison is 0 or 2. If it is 0, the final mixed mark, against the fixed driver 1, forces any passing even moving value also to be 0. Otherwise the first rigid negative gate has an exact finite upper bound B on c as in the one-sided proof. This now bounds all candidate labels, since c must be in [q,B) and incorrect canonical values below p can only lie in the *actual terminal prime gap*. In the replay, all 1,511 passing canonical candidates below p also give apex 1. All 6,117 passing canonical candidates above p do the same. The reflection identity certifies the rest without a lower bound on x.

## Replay

```js
const top=139999,limit=140300,Q=new Uint8Array(limit+1).fill(1);
Q[0]=Q[1]=0;
for(let d=2;d*d<=limit;d++)if(Q[d])
  for(let n=d*d;n<=limit;n+=d)Q[n]=0;
let D=[2],q=2,eligible=0,between=0,up=0;
for(let p=3;p<=top;p+=2)if(Q[p]){
  const N=[p];let r=p,last,sum=0,B=0;
  for(let j=0;j<D.length;j++){
    if(j===D.length-1)last=r;
    sum+=D[j];
    const d=r-D[j];
    if(!B&&d<0&&d%4)B=sum;
    N.push(r=Math.abs(d));
  }
  if(p>=13&&(r!==1||D.at(-1)!==1||(last!==0&&last!==2)))
    throw Error("true-prefix data: "+p);
  if(p>=13&&last===2){
    eligible++;
    if(!B||B>limit)throw Error("missing cutoff: "+p);
    for(let c=q+(p-q)%8;c<B;c+=8){
      let y=c,j=0;
      for(;j<D.length;j++){
        if(j===D.length-1&&y<=1)break;
        y=Math.abs(y-D[j]);
        if((y-N[j+1])%8)break;
      }
      if(j<D.length)continue;
      if(y!==1)throw Error([p,c,y]);
      if(c<p)between++;
      if(c>p)up++;
    }
  }
  D=N;q=p;
}
if(eligible!==6491||between!==1511||up!==6117)
  throw Error([eligible,between,up]);
```

Scope: all integer labels on one changed terminal, with the full mod-8 read and binary mixed signs. This does not resolve the [genuine interior aliases with the full sign chamber](https://github.com/eliottcassidy2000/math/blob/fcc46c297746cc0b2842da0b9b1ee0ad7b13e5a2/research/gilbreath-actual-full-sign-chamber-prime-height-aliases.md) and is not a proof of Gilbreath.

## Stronger replay: no separate signs are needed, even with unordered labels

Using [Hardy's exact endpoint-only propagation](https://github.com/eliottcassidy2000/math/blob/e374fa8453be9118aa73fa948ea128666a06bbfb/research/hardy-gilbreath-exact-residue-interval-terminal-readout.md), we can drop the mixed marks entirely. For every modulus M the reflection argument above gives the exact same folded possibilities as starting with all c≥q congruent to p modulo M. Indeed the first output can only be a nonnegative integer of residue p−q, and each such output is realized on that canonical branch. In Hardy's replay change the lower endpoint from p−8 floor((p−q−1)/8) to p−8 floor((p−q)/8), and change the expected both count to 7,235. The latter count includes canonical values equal to the penultimate prime. The exact rerun over all 13,005 prefixes returns largest=1 and no witness. Thus mod 8 **alone** determines the leading apex throughout the checked range for an arbitrary single integer terminal replacement. It is sharp among powers of two: at true endpoint 13, replacing it by 25 gives apex 5 while preserving the full triangle mod 4.

## Mod 3 already suffices, and it is the least nontrivial modulus

The same signed-branch progression test works with an odd modulus: if both signs survive, their common output residue must be zero, so their progression intervals touch at zero. It never uses a parity assumption on the new label. On all 13,005 checked endpoints, **mod 3 alone** suffices for every integer replacement. Moduli 5, 6, 7 and 8 also suffice; 2 and 4 fail already at 13. The largest first-coalescence depth for each successful modulus in this list is exactly **61**, at 40,693. This is the depth along the moving diagonal; the smaller depth previously obtained for larger replacements used a stricter initial range. Here is the optimized replay, which also tracks the first depth at which only one value survives.

```js
const K=139999,S=new Uint8Array(K+1).fill(1),P=[];
S[0]=S[1]=0;
for(let p=2;p*p<=K;p++)if(S[p])for(let n=p*p;n<=K;n+=p)S[n]=0;
for(let p=2;p<=K;p++)if(S[p])P.push(p);
const norm=(x,M)=>((x%M)+M)%M, mod=[2,3,4,5,6,7,8];
const fail={},tops={};
let D=new Int32Array(P.length),N=new Int32Array(P.length);
D[0]=2;
for(let i=1;i<P.length;i++){
 const p=P[i],q=P[i-1];let v=p;N[0]=p;
 const live=p>=13?mod.filter(M=>!(M in fail)):[];
 const F=live.map(M=>[p-M*Math.floor((p-q)/M),Infinity]);
 let unresolved=live.map((_,j)=>j);
 for(let k=0;k<i;k++){
  const b=D[k],w=Math.abs(v-b);
  for(let ell=unresolved.length-1;ell>=0;ell--){
   const j=unresolved[ell],M=live[j],[lo,hi]=F[j];
   const want=w%M,res=norm(v-b,M);let l=Infinity,h=-Infinity;
   if(want===res){
     const a=lo<b?b+norm(lo-b,M):lo;
     if(a<=hi){l=a-b;h=hi-b;}
   }
   if(want===norm(-res,M)){
     const b0=hi>b?b-norm(b-lo,M):hi;
     if(b0>=lo){l=Math.min(l,b-b0);h=Math.max(h,b-lo);}
   }
   if(l>h)throw Error([i,k,M]);
   F[j]=[l,h];
   if(l===h){
     unresolved.splice(ell,1);
     if(!tops[M]||tops[M][0]<k+1)tops[M]=[k+1,p];
   }
  }
  v=w;N[k+1]=v;
 }
 if(p>=13&&v!==1)throw Error("prime apex");
 for(const j of unresolved)fail[live[j]]=[p,...F[j]];
 [D,N]=[N,D];
}
if(P.length-5!==13005||String(Object.keys(fail))!=="2,4"||
   fail[2][0]!==13||fail[4][0]!==13||
   [3,5,6,7,8].some(M=>String(tops[M])!=="61,40693"))
 throw Error([fail,tops]);
```
