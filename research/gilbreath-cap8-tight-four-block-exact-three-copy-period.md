# Exact periodic twelve-start span for the tight Gilbreath four-window block

Starting from the [two-copy theorem and circular gap test](https://github.com/eliottcassidy2000/math/blob/23040c4f0f42c98c3c09ade1c9acd0f8fe52e5d3/research/gilbreath-cap8-tight-four-block-exact-repetition-period.md), place the fixed tight four-window block at offsets 0,D,2D. The minimum positive period is exactly

```
D = 1890266223068606620141396059070875131760
  = 5326696 × 354866548244654213445144243086310.
```

The corresponding twelve-start span is 3780532446137213240282792119160897202330. This is only for equally spaced copies of that fixed marked block, in the modular relaxation. It does not bound arbitrary twelve starts or certify prime occurrence.

## From mandatory product to the actual first period

Let U be the 164 sites required to be prime in the base block. If p divides D there is no new obstruction. Otherwise divide the sites by D mod p and reject exactly when every circular gap is at most 3. No prime p>492 can be covered. Combine all primes that force division of D into M=354866548244654213445144243086310; the wheel is already contained in M. For D=M k, two of the remaining clocks, 103 and 107, allow respectively only 3 and 11 classes of k. Merge their allowable classes by CRT and visit the resulting 33 arithmetic progressions in strictly increasing global order. The first passing candidate above zero is the 15,951st; all earlier ones failed at least one further prime. This is the same principle as [the marked overlap atlas B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and [the residue fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rectangular-gap-fence-unique-negative-slope.md): preserve the common marked slope while compressing the search, not separate allowable counts.

## Replay (JavaScript)
```js
const words = ["1212313212331333234231243242313321234321",
               "1233132123313332342312432423133212342121"];
const starts = [0,32868646230,163542359400,1019146938810];
const U = starts.flatMap((s,i)=>{
  const v=[...words[i>>1]];
  if(i===0||i===3) v.reverse();
  return [s,...v.map(d=>s+=2*Number(d))];
});
const primes=[], bank=[];
for(let p=2;p<=3*U.length;p++){
  if(primes.some(q=>p%q===0)) continue;
  primes.push(p);
  const R=[...new Set(U.map(x=>x%p))], g=[true];
  if(R.length===p) throw Error("base obstruction");
  for(let d=1;d<p;d++){
    let inv=1; while(inv*d%p!==1) inv++;
    const t=R.map(x=>x*inv%p).sort((a,b)=>a-b);
    g[d]=t[0]+p-t.at(-1)>3 || t.slice(1).some((x,i)=>x-t[i]>3);
  }
  bank.push({p,g});
}
const forced=bank.filter(({g})=>!g.slice(1).some(Boolean));
const M=forced.reduce((v,{p})=>v*BigInt(p),1n);
const tests=bank.filter(({g})=>g.some(x=>!x)).filter(t=>!forced.includes(t))
                .map(({p,g})=>({p,ok:k=>g[k%p*Number(M%BigInt(p))%p]}));
const a=tests.find(x=>x.p===103), b=tests.find(x=>x.p===107);
const stride=a.p*b.p, good=[];
for(let k=0;k<stride;k++) if(a.ok(k)&&b.ok(k)) good.push(k);
let seen=0, answer=0;
outer:for(let base=0;base<=5326696;base+=stride)
  for(const r of good){
    const k=base+r;
    if(!k||k>5326696) continue;
    ++seen;
    if(tests.every(t=>t.ok(k))){answer=k;break outer;}
  }
if(answer!==5326696||seen!==15951||good.length!==33) throw Error("first hit");
const period=M*BigInt(answer);
if(period!==1890266223068606620141396059070875131760n
   || 2n*period+1019146938810n!==3780532446137213240282792119160897202330n)
   throw Error("period or span");
```
