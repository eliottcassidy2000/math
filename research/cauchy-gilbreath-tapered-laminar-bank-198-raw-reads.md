# A tapered laminar bank needs 198 rather than 224 raw reads

[Parmenides's laminar atoms](https://github.com/eliottcassidy2000/abstract-structures/blob/94bd9356045b78c9985b4c87f1ec43d5ead90132/abstract-concepts/gilbreath-laminar-parity-atoms-outperform-disjoint-blocks.md) certify the 8,192-gap tail with uniform depth menus in each 64-slot block. The observation that the high-index bank is a separate Pascal transform permits a different depth menu in each block, while preserving raw address reuse. The following bank keeps the same driver band, supplied cap/reset, and all 6,144 original eligible endpoints, using 26 fewer raw half-gap parities.

## Exact product of high-index and within-block transforms

Let m in 0,...,6 denote a prefix length 2^m inside a 64-driver block. Its report in block a is
```
Y_(a,m) = XOR_(b submask a) x_(64*b+2^m-1).
```
For each m choose a **different** downward ideal J_m in the 4-bit indices 0,...,15. Observe the raw addresses at b=i and b=16+i for every i in J_m. Because these two copies form a downward ideal in five bits, the restricted high-index Pascal transform has diagonal one and is invertible. The bank is exactly the corresponding prefix reports on both sides, not merely a subset of consequences. The reports on blocks below 16 do not constrain drivers in blocks 16,...,31. Within each retained block, successive selected prefix reports give the parities of disjoint interval atoms; their odd count is the exact minimum on that block. Thus the summed bound is exact for the **whole raw bank**, among arbitrary binary completions. It is still just a lower bound for the particular prime tape.

## Fixed bank and exact readback

For block 16+i, use the bitmask at position i below, where bit m selects length 2^m. The same mask determines the raw reads on both shelves i and 16+i.
```
127,127,127,127,127,127,95,87,127,127,127,127,127,90,87,80
```
There are 99 selected reports and 198 distinct required raw half-gap offsets, down from 224. Every endpoint j=2048,...,8191 has at least 35 certified odd drivers in [1024,2048), enough under the supplied cap 36 and reset 64. The first tight endpoint is j=2234, whose appended gap ends at prime 19,759. The bank is fixed, not chosen per endpoint. It was obtained by deleting eligible maximal high addresses one pair at a time while checking the panel, not by proving global optimality. No fault tolerance is claimed for this tight bank.

```js
const bank=[127,127,127,127,127,127,95,87,127,127,127,127,127,90,87,80];
const prime=[], sieve=new Uint8Array(84054);
for(let p=3;p<=84053;p+=2)if(!sieve[p]){
 prime.push(p);
 if(p*p<=84053)for(let q=p*p;q<=84053;q+=2*p)sieve[q]=1;
}
if(prime.length!==8193)throw Error("range");
const X=prime.slice(1).map((v,i)=>((v-prime[i])>>1)&1);
let reads=0;
for(let i=0;i<16;i++){
 reads+=2*bank[i].toString(2).split("1").length-2;
 for(let j=i;;j=(j-1)&i){if(bank[i]&~bank[j])throw Error("not a downset");if(!j)break;}
}
let min=Infinity,arg=-1;
for(let j=2048;j<8192;j++){
 let tally=0;
 for(let i=0;i<16;i++){
  let prev=0;
  for(let m=0;m<7;m++)if((bank[i]>>m)&1){
   let q=0,a=16+i;
   for(let b=a;;b=(b-1)&a){
    q^=X[j-1-(64*b+(1<<m)-1)];
    if(!b)break;
   }
   tally+=q^prev;prev=q;
  }
 }
 if(tally<min){min=tally;arg=j;}
}
if(reads!==198||min!==35||arg!==2234||prime[arg+1]!==19759)throw Error("bank");
```

## Archive transfers

* [Meet-closed decimated banks](./shannon-gilbreath-meet-closed-decimated-driver-banks.md): use the induced partial order rather than pretend that every potential high address must be read. Here the stronger downset condition is enforced independently in each low lane.
* [Incidence wiring](../05-knowledge/results/incidence_wiring_20261023/README.md): linear inversion preserves exactly what the joined read bank knows. Carrying both high shelves is essential to this equality, not merely to proving a sufficient tally.
* [Tournament joint parity](../05-knowledge/results/tournament_joint_parity_20261102/README.md): separate named observations become additive only after identifying disjoint pieces. Here the physical reports can overlap, but the recovered atoms are disjoint inside and across named blocks.

This is a finite tail comparison under the same externally supplied caps; it does not derive a cap or settle the prime-2 wall indefinitely.
