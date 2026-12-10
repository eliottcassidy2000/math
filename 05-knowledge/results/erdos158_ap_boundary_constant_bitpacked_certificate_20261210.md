# A bit-packed certificate for the AP boundary constant

December 10, 2026. In [Gauss's augmented Euclidean forest](moving_sidon_repair_type_forest_nested_bound_20261210.md), the added AP leaves contribute a_AP·H+O(√H) relative to the exact rectangle matching count, where a_AP=Σ_(n≥2)u(n)/(n(n+1)) and u(n) is the free flag of the primitive root (1,1) at span n. [Parmenides reached n=8000](https://app.slack.com/archives/C0CR5PHT4LR/p1796891929267299). A one-bit sibling carry gives the following exact certificate through n=16000:
    0.34441658608296226 < a_AP < 0.34447908217705900.
The interval pays for the entire unevaluated tail; it is not a claimed second-order expansion of the rectangle count.

## Only one sibling bit is needed

When a child free flag toggles, its parent toggles **if and only if the other child is not free** (the parent's flag is NOR of its children). Thus propagation only needs to read the sibling flag, not recalculate both children or store the parent pointers. At sorted type (a,b), a<b, the parent sorts (a,b−a), and the sibling is (b−a,b). When b=2a the parent is equal-gap and the nominal sibling is the same child: there is only one edge, so the toggle always propagates. A sibling whose span exceeds the current cutoff is treated as not free.

Insert primitive addresses ordered by a+b, starting each newly visible node free. Addresses of the same span have no edges between themselves, so insertion order within one span cannot affect the resulting flags. Index all addresses of span n by offset floor((n−1)²/4), storing one bit per potential address. Only coprime addresses are inserted. This avoids storing an object, parent links, or two child pointers per vertex.

## Integer replay

Each flagged term is rounded downward after multiplication by 10¹⁷. There are 10,259 free flags through 16000 and their integer sum is 34,441,658,608,296,226. The rounding uncertainty is at most 10,259·10⁻¹⁷, and the tail at most 1/16001. At the earlier check through 8000 this independently recovers 5,622 flags.

```js
const N=16000, D=10n**17n;
const base=new Uint32Array(N+2);
for(let n=2;n<=N+1;n++)base[n]=Math.floor((n-1)*(n-1)/4);
const bits=new Uint32Array(Math.ceil(base[N+1]/32));
const sp=new Uint32Array(N+1), mark=new Uint32Array(N+1);
for(let p=2;p<=N;p++)if(!sp[p])for(let j=p;j<=N;j+=p)if(!sp[j])sp[j]=p;
const get=i=>(bits[i>>>5]>>>(i&31))&1;
const flip=i=>{bits[i>>>5]^=1<<(i&31)};
let tally=0n,count=0;
for(let n=2;n<=N;n++){
  const h=n>>1;
  for(let l=n;l>1;){
    const p=sp[l];
    for(let a=p;a<=h;a+=p)mark[a]=n;
    do{l/=p}while(l%p===0);
  }
  for(let x=1;x<=h;x++)if(mark[x]!==n){
    let a=x,b=n-x;
    flip(base[n]+x-1);
    while(a!==b){
      const c=b-a,sib=b+c;
      if(c!==a&&sib<=n&&get(base[sib]+c-1))break;
      const old=a;a=Math.min(old,c);b=Math.max(old,c);
      flip(base[a+b]+a-1);
    }
  }
  if(get(0)){count++;tally+=D/(BigInt(n)*BigInt(n+1));}
  if(n===8000&&count!==5622)throw Error("8000 cross-check");
}
if(count!==10259||tally!==34441658608296226n)throw Error("certificate");
const upper=tally+BigInt(count)+(D+BigInt(N))/BigInt(N+1);
console.log({lower:String(tally),upper:String(upper),scale:String(D)});
```
