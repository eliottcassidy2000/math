# The observed mod-32 face law needs only one higher bit

The [Paley four-face census](https://github.com/eliottcassidy2000/abstract-structures/blob/3c277d255fee5b4cc0589be6058f2e3d4f944875/abstract-concepts/elliptic-paley-four-value-fiber-and-prime-power.md) asks whether the six arcs and four exact cubic traces determine the remaining quartic trace modulo 32. In the seven complete normalized censuses at p=79,103,271,331,599,719,1039, a stronger compression holds: retain the six arcs, the four cubic residues mod 16, and **the sum of the four cubic traces mod 32**. Those determine the quartic residue mod 32. For every one of the seven primes this XOR of the four fifth bits was the **unique linear combination of those bits** that sufficed.

This is an empirical strengthening, not a proof for all finite fields. It also shows that merely retaining the four trace residues mod 16 is not enough. At p=79, the two normalized frames (0,1,2,10) and (0,1,2,21) have all six arcs in increasing order, and face vectors (0,-16,0,-8) and (0,0,-16,8), respectively. They match componentwise mod 16 but the quartic traces are -8 and +8. These are not a counterexample to the original exact-face question, because their exact face traces differ.

## Replay

Use the Legendre trace table T(l) for (0,1,l). For a normalized frame (0,1,b,d), the four cubic traces in lexicographic triple order are T(b), T(d), chi(b)T(d/b), chi(b-1)T((d-1)/(b-1)). The quartic trace is chi(b-d)T((1-d)b/(b-d)): apply the change t=(1-d)x/(x-d) and remove a square factor. All cubic traces are divisible by four because the cubics have full rational two-torsion and p=3 mod 4.

```js
for(const p of [79,103,271,331,599,719,1039]){
  const s=new Int8Array(p);s.fill(-1);s[0]=0;
  for(let x=1;x<p;x++)s[x*x%p]=1;
  const inv=new Int32Array(p); inv[1]=1;
  for(let a=2;a<p;a++)inv[a]=p-(Math.floor(p/a)*inv[p%a])%p;
  const T=new Int16Array(p);
  for(let a=2;a<p;a++)for(let x=2;x<p;x++)T[a]-=s[x]*s[x-1]*s[(x-a+p)%p];
  const parity=x=>{let v=0;while(x){x&=x-1;v^=1;}return v;};
  const first=new Map(), D=new Set();
  for(let b=2;b<p;b++)for(let d=2;d<p;d++)if(b!==d){
    const k0=(s[b]+1)/2+(s[d]+1)+2*(s[b-1]+1)+4*(s[d-1]+1)+8*(s[(d-b+p)%p]+1);
    const f=[T[b],T[d],s[b]*T[d*inv[b]%p],s[b-1]*T[(d-1)*inv[b-1]%p]];
    const bd=(b-d+p)%p;
    const z=s[bd]*T[((1-d+p)*b%p)*inv[bd]%p];
    let k=k0, t=(z>>4&1)<<4;
    f.forEach((a,i)=>{k=k*4+(a>>2&3);t|=(a>>4&1)<<i;});
    if(first.has(k))D.add(t^first.get(k));else first.set(k,t);
  }
  const masks=Array.from({length:16},(_,i)=>i).filter(m=>[...D].every(e=>parity(e&m)===(e>>4)));
  if(String(masks)!=="15")throw Error("unexpected bit mask");
}
```
