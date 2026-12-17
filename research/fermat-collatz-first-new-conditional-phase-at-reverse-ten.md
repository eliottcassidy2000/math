# The first non-root conditional phase enters at reverse length ten

In the [depth-64 no-111 fresh-join census](https://github.com/eliottcassidy2000/math/blob/3387c99cb9991a9d784bbf7b71029bbcddfc4547/research/fermat-collatz-no-111-sharp-64-8-dyadic-ternary-fresh-join-census.md), call a certificate *conditional* when its inverse odd count exceeds its forward odd count, so it needs a nontrivial ternary seed mark. Count fresh branches with a strict slope below one, hence valid for sufficiently large positive lifts of a compatible phase. Reverse budgets through nine add no non-root conditional residues. **At budget ten, they add exactly eleven residues modulo 729** beyond the root bank, for each of the three early forward branches.

The letters below are in order from the landing backwards (0 means double, 1 means the odd inverse). All three forward prefixes are shared by the no-111 survivors.

| landing | forward prefix | reverse tape | smaller root | additional seed residues |
| ---: | --- | --- | --- | --- |
| 4 | 1101 | 0011101111 | (64x−33)/81 | x≡60 mod 81, nine lifts mod 729 |
| 1 | 1 | 0010111111 | (512x−537)/729 | x≡273 mod 729 |
| 1 | 1 | 0011011111 | (512x−569)/729 | x≡592 mod 729 |

The root alone covers 335 of 729 residues at budget ten; adding later landings gives 346 of 729. Ten of the eleven extra residues are divisible by 3, so their root cannot take any odd inverse after any number of doublings. The other extra residue also fails the full ten-step root test. This is genuinely additional address coverage, not a changed denominator. Combined with the unchanged dyadic whole-class count 29,411 at this budget, it leaves `44719*(729−346) = 17,127,377` joint residue classes at horizon 64; the extension concerns the same finite model, not arbitrary descent or the fixed Pell square-join cutoff.

## Exact replay

```js
function early(R){
 const P=[1n],Q=[1n]; for(let j=1;j<=3*R;j++){P.push(P.at(-1)*3n);Q.push(Q.at(-1)*2n);}
 const masks=new Map;
 const gcdInv=(a,m)=>{let b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}return (u%m+m)%m;};
 const D=Number(P[R]);
 const root=new Uint8Array(D);
 function mark(n,k,C,incoming,B) {
  function walk(a,b,s,e){
   if(s>k&&a<=Q[n]*P[s]&&(a<Q[n]*P[s]||b<0n)){
    if(b%P[k]===0n){const m=P[s-k],z=((-b/P[k])*gcdInv(a/P[k],m)%m+m)%m;
      for(let i=Number(z);i<D;i+=Number(m))B[i]=1;}
   }
   if(e===R)return;
   walk(2n*a,2n*b,s,e+1);
   walk(2n*a,2n*b-Q[n]*P[s],s+1,e+1);
  }
  if(n===0||incoming===1)walk(2n*P[k],2n*C,0,1);
  if(n===0||incoming===0)walk(2n*P[k],2n*C-Q[n],1,1);
 }
 mark(0,0,0n,-1,root);
 function scan(w,k,r,c,B){
  const n=w.length;
  if(k>=R){masks.set(w,B);return;}
  for(let t=0;t<2;t++){
   if(t&&r===2||P[k+t]<=Q[n+1])continue;
   const W=w+t,K=k+t,C=t?3n*c+Q[n]:c,next=B.slice();
   if(K<R)mark(n+1,K,C,t,next);
   scan(W,K,t?r+1:0,C,next);
  }
 }
 scan("",0,0,0n,root);
 const M=[...masks].map(([w,a])=>[w,a.reduce((x,y)=>x+y),[0,1,2].map(z=>a.reduce((x,y,j)=>x+(j%3===z?y:0),0))]);
 return {mod:D,root:root.reduce((x,y)=>x+y),M,P:[...masks].map(([w,a])=>[w,Array.from({length:R+1},(_,k)=>3**k).find(h=>a.every((x,i)=>x===a[i%h]))]), rootP:Array.from({length:R+1},(_,k)=>3**k).find(h=>root.every((x,i)=>x===root[i%h]))};
}
const a=early(9), b=early(10);
if(a.root!==9045||a.M.some(z=>z[1]!==9045)||b.root!==27135||b.M.length!==3||b.M.some(z=>z[1]!==28026)||b.P.some(z=>z[1]!==729))throw Error("conditional mask");
```
Up through budget nine, monotonicity of certificate availability alone does not prove the root/non-root equality for smaller budgets, because both masks grow; run the same small calculation for each budget 1,…,8 and check their equality. The recursively split states stop as soon as the forward odd count reaches the reverse budget, since conditional residues are no longer possible. The affine tape in each row checks a literal smaller branch: substitute the marked residue and lift, then check exact positivity and the first incoming parity difference. As in the earlier census, conjugate residues that pass but use a different seed are not counted.
