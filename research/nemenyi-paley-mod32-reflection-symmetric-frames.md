# Paley mod-32 parity holds for every reflection-symmetric branch frame

The [canonical extension-cell reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/4609467960d7b0b74994b4f308c0266875737d1a/abstract-concepts/paley-mod32-one-canonical-tournament-cell.md) predicts just the parity of one cell. For **every affine reflection-symmetric four-anchor set** over any odd F_q with q≡3 mod 4, the prediction is a theorem. The reflection pairs all qualifying exterior vertices except possibly its midpoint, and the midpoint matches exactly in the strong-tournament case with q≡3 mod 8. Asymmetric frames remain open.

## Pairing

Translate so the midpoint is zero; translation changes no difference sign or trace. Order the anchors as (u,−u,v,−v), where u,v are nonzero and not equal up to sign. Since −1 is nonsquare, choose u and v square by naming the corresponding sign in each pair. Write e=χ(2), A=χ(v−u), and B=χ(v+u). The six upper-triangular arc signs are exactly
```
              u→−u   u→v   u→−v   −u→v   −u→−v   v→−v
                −e     A      −B        B       −A      −e.
```
The outdegree rule for the canonical set M now reduces to eight cases:
```
 e    A    B      frame type       M
 −    −    −      transitive      {u,−v}
 −    −    +      strong          {−u,−v}
 −    +    −      transitive      {−u,v}
 −    +    +      strong          {−u,−v}
 +    −    −      strong          {u,v}
 +    −    +      transitive      {u,−v}
 +    +    −      strong          {u,v}
 +    +    +      transitive      {−u,v}
```
These cases use only the displayed six arcs. Each selected set contains one anchor from each reflected pair. Since χ(−x−a)=−χ(x+a) for exterior x, the map x↦−x preserves the selected cell and acts in pairs outside its unique fixed point x=0. The midpoint has plus signs at precisely {−u,−v}, since u and v were chosen square. It belongs exactly to the strong cases with e=−1. By the quadratic character of two, e=−1 iff q≡3 mod 8 in this setting: the prime field has the same residue mod eight as q (the extension degree is odd) and its square character is preserved. Hence the canonical parity is as predicted in all eight cases.

The cell count itself need not vanish or be determined by the lower faces. This argument proves only its parity, and only on the stated class. It concerns local trace data, not BSD rank.

## Larger prime-power checks (separate from the proof)

Using the same corrected coefficient and offset table with no refitting, all **47,011,592** frames over F_19³ and **147,975,060** over F_23³ passed. Both fields here use t³−t+4. This agrees independently with the [19³ replay](https://github.com/eliottcassidy2000/abstract-structures/blob/25569f8967c3fba4fc96bfbf11bb2743588140a9/abstract-concepts/paley-mod32-field-19-cubed-replay.md), and adds 147,974,640 genuinely new normalized frames over F_23³ (only 420 come from the prime subfield). The scan uses exact modular arithmetic; a complete nonzero multiplicative power table certifies the generator, and the character-sum and Legendre reduction are the same as in the [previous field replay](https://github.com/eliottcassidy2000/math/blob/395ab42533aca28ae529cc6b395046fe7d92e9fc/research/nemenyi-paley-affine-mod32-prime-powers-and-transport.md).

```js
const TC=[20,80,16,17,84,68,80,5,65,5,20,21,20,4,65,20,17,16,80,20,68,17,5,21,81,80,65,5,17,68,1,17],AT={"3":[0,0,8,0,24,0,0,0,0,0,0,24,0,8,0,0,0,8,0,0,0,0,0,24,24,0,0,0,0,0,8,0],"7":[0,0,0,0,16,0,16,0,16,16,16,16,16,0,16,0,0,0,0,0,16,16,16,16,16,16,0,0,16,16,0,0],"11":[0,0,24,0,8,0,0,0,0,0,0,8,0,24,0,0,0,24,0,0,0,0,0,8,8,0,0,0,0,0,24,0],"15":[0,0,16,0,0,0,16,0,16,16,16,0,16,16,16,0,0,16,0,0,16,16,16,0,0,16,0,0,16,16,16,0]};
function checkCube(p){
 const P=p*p,q=P*p,mod=x=>(x%p+p)%p;
 const ids=Array.from({length:p},(_,i)=>i);
 const c=ids.find(c=>ids.every(x=>mod(x*x*x-x+c)));
 if(c===undefined)throw Error('no chosen irreducible');
 const lo=new Uint16Array(P*P),hi=new Uint16Array(P);
 for(let a=0;a<P;a++)for(let b=0;b<P;b++)lo[a*P+b]=mod(a%p-b%p)+p*mod(Math.floor(a/p)-Math.floor(b/p));
 for(let a=0;a<P;a++)hi[a]=P*mod(Math.floor(a/p)-a%p);
 const low=new Uint16Array(q),high=new Uint8Array(q);
 for(let a=0;a<q;a++){low[a]=a%P;high[a]=Math.floor(a/P);}
 const sub=(a,b)=>lo[low[a]*P+low[b]]+hi[high[a]*p+high[b]];
 const prod=(a,b)=>{
  const a0=a%p,a1=Math.floor(a/p)%p,a2=high[a],b0=b%p,b1=Math.floor(b/p)%p,b2=high[b];
  const D=a2*b2,E=a2*b1+a1*b2;
  return mod(a0*b0-c*E)+p*mod(a0*b1+a1*b0+E-c*D)+P*mod(a0*b2+a1*b1+a2*b0+D);
 };
 let log=new Int32Array(q),ex=new Uint16Array(2*(q-1)),g=2;
 for(;g<q;g++){
   log.fill(-1);let x=1,i=0;
   for(;i<q-1&&log[x]<0;i++){log[x]=i;ex[i]=x;ex[i+q-1]=x;x=prod(x,g);}
   if(i===q-1&&x===1)break;
 }
 if(g===q)throw Error('log proof failed');
 const mul=(a,b)=>a&&b?ex[log[a]+log[b]]:0,inv=a=>ex[q-1-log[a]];
 const S=new Int8Array(q),F=new Int16Array(q),pre=new Int8Array(q);
 for(let a=1;a<q;a++)S[a]=log[a]&1?-1:1;
 for(let a=1;a<q;a++)pre[a]=S[a]*S[sub(a,1)];
 for(let a=2;a<q;a++){let n=0;for(let x=2;x<q;x++)n-=pre[x]*S[sub(x,a)];F[a]=n;}
 let checked=0;
 for(let a=2;a<q;a++){
  const A=sub(a,1),u=inv(a),v=inv(A),aS=S[a],AS=S[A];
  for(let b=2;b<q;b++)if(a!==b){
   const B=sub(b,1),z=sub(b,a),s=S[z];
   const k=(aS>0?1:0)|(S[b]>0?2:0)|(AS>0?4:0)|(S[B]>0?8:0)|(s>0?16:0);
   const tc=TC[k],q4=-s*F[mul(mul(a,B),inv(z))];
   const rhs=q+1+AT[q%16][k]+(1+2*(tc&1))*F[a]+(1+2*((tc>>2)&1))*F[b]+(1+2*((tc>>4)&1))*aS*F[mul(b,u)]+(1+2*((tc>>6)&1))*AS*F[mul(B,v)];
   if((q4-rhs)&31)return {p,q,a,b,q4,rhs,checked};
   checked++;
  }
 }
 return {p,q,g,c,checked};
}
const r=[19,23].map(checkCube);
if(JSON.stringify(r)!=="[{\"p\":19,\"q\":6859,\"g\":19,\"c\":4,\"checked\":47011592},{\"p\":23,\"q\":12167,\"g\":23,\"c\":4,\"checked\":147975060}]")throw Error(JSON.stringify(r));
console.log(r);
```
