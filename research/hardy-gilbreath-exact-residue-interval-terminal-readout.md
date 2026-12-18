# Exact residue intervals certify the whole last-label range

The [first-rigid-gate calculation](https://github.com/eliottcassidy2000/math/blob/b91006b4dced5e87758606c4be82494bad4d5b5a/research/cauchy-gilbreath-first-rigid-gate-mod8-terminal-alias-cutoff.md) bounds larger replacements in a finite collar. An alternative gives the entire set of possible apices directly, without a finite collar or a candidate loop. On the **13,005** leading prime prefixes ending from 13 through 139,999, any integer replacement strictly bigger than the preceding prime and preserving the **triangle mod 8 alone** gives apex 1. This includes both larger replacements and smaller replacements that leave the row increasing. In 6,210 prefixes the initial residue class includes smaller replacements; the proof does not assume that they are prime. This is a finite single-terminal statement, not a result on a changed interior mark, multiple replacements, or the infinite prime wall.

## Exact interval update

Keep the fixed drivers b and the true moving residues on the last diagonal. At any step, the set of possible moving values is a single progression interval: all points between L and H in one class mod M, with H allowed to be infinite. Initialize it with all legal last labels in the requested interval and in the original residue class. Split at b; the positive branch sends y to y−b and the negative branch sends y to b−y. On either branch, the new residue is constant. Discard the branch if that residue is wrong.

If both branches survive, their output residues must coincide. This is possible only when the residue of y−b is zero or (for even M) M/2. If both branches are nonempty, the input interval crosses the fold. When its offset is zero, both branches include b and the images start at zero. When the offset is M/2, both images contain M/2. Hence in either case the image progression intervals overlap, and retaining the outermost two endpoints is exact. A prescribed comparison sign, if given separately, simply removes one branch before taking the interval. By induction the final interval is exactly the set of reachable apices, not an outer enclosure.

For M divisible by 4, a mixed-parity comparison is **redundant once both input residues and the output residue are kept**. The signed input difference is odd; its two absolute-value branch residues differ by twice an odd number, so they cannot coincide modulo M. Thus the checked mod-8 result above does not need the separate mixed mark. This does not say that every gate's sign is known: even differences can still have coinciding branch residues.

The [archive's bounded last-gap intervals](https://github.com/eliottcassidy2000/math/commit/57cdd40581a820e4640c7ac2c1f39e640397af77) keep the address interval; the [first-hit dilation](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1) keeps the depth. The exact fold update keeps both. Its key additional step is that equal-residue branches meet *at the same nearest point* rather than producing a disconnected set.

## Replay

The lower terminal endpoint is the least value above the preceding prime congruent to the true endpoint. The upper endpoint starts at infinity. The algorithm takes one constant-size update per last-diagonal gate and never enumerates terminal values.

```javascript
function norm(d,M){let r=d%M;return r<0?r+M:r}
function step(lo,hi,b,old,M) {
 const d=(old-b),want=norm(Math.abs(d),M),res=norm(d,M);
 let l=Infinity,h=-Infinity
 if(want===res){
  const a=lo<b?b+norm(lo-b,M):lo
  if(a<=hi){l=a-b;h=hi-b}
 }
 if(want===norm(-res,M)){
  const last=hi>b?b-norm(b-lo,M):hi
  if(last>=lo){l=Math.min(l,b-last);h=Math.max(h,b-lo)}
 }
 return [l,h]
}
const Pmax=139999,S=new Uint8Array(Pmax+1).fill(1),P=[];
S[0]=S[1]=0;for(let p=2;p*p<=Pmax;p++)if(S[p])for(let j=p*p;j<=Pmax;j+=p)S[j]=0
for(let p=2;p<=Pmax;p++)if(S[p])P.push(p);
let D=[2],largest=0,checks=0,both=0,lowWitness=null
for(let i=1;i<P.length;i++){
 const p=P[i],prev=P[i-1],L=p-8*Math.floor((p-prev-1)/8)
 let lo=L,hi=Infinity,v=p;const N=[p]
 for(const b of D){
   if(lo!==hi){[lo,hi]=step(lo,hi,b,v,8);if(lo>hi)throw Error('true value lost')}
   else lo=hi=Math.abs(lo-b)
   v=Math.abs(v-b);N.push(v)
 }
 if(p>=13){
  checks++;if(L<p)both++;
  if(lo!==1||hi!==1){lowWitness??=[p,L,lo,hi]}
  if(Number.isFinite(hi))largest=Math.max(largest,hi)
 }
 D=N
}
if(checks!==13005||both!==6210||lowWitness!==null||largest!==1)throw Error("census");
return {checks,both,lowWitness,largest}
```
