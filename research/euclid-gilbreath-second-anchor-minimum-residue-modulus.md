# The second prime anchor needs modulus 75, not 1,155, for endpoint-only decoding

[Parmenides's endpoint decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/a87889198d247ef1eb015b8897f316149c818ea6/abstract-concepts/gilbreath-quartic-fibre-exact-cap-curve-and-one-endpoint.md) opens a modulus trade. In the actual 4,080-gap window after 159,999,997, the terminal site is 160,076,647 and the maximum half-gap is **75**. It occurs once, at index 727 from 160,013,279 to 160,013,429. Every other half-gap is at most 62.

For named site residues modulo any odd m, positivity and invertibility of 2 give each half-gap as r_i+m a_i, 1≤r_i≤m and a_i≥0. Thus endpoint-only decoding with zero additional moment reads works at **m=75**, with the strict upper fence **160,076,797** at the terminal site. This is the smallest odd site modulus that can work with just an upper fence in the cap-8,192 synthetic model: for m<75 at least one actual a_i is positive, and choosing all a_i=0 gives a different admissible tape with an earlier endpoint, so no upper bound retaining the actual tape can exclude it. The new m=75 fence is sharp: adding one lift of size 75 to any half-gap raises the endpoint by exactly 150 and respects the cap.

## Six residue bits per site plus twelve side bits

For any odd m from 63 through 73 there is precisely one nonzero coefficient a_i, equal to one at index 727. With the terminal endpoint exact, the entire fiber has exactly 4,080 states: add m to any one of the 4,080 residues. If only the same type of strict upper fence is given, namely terminal site <160,076,647+2m, include the all-minimal tape as well, giving 4,081 states. These tapes all respect cap 8,192. Either count requires exactly 12 encoded side bits. The index is read by one weighted lifted-gap sum Σ i a_i modulo 4,096, where 0 means no increment. In particular **m=63** uses six bits per residue instead of seven at m=75 and pays only 12 bits globally. This weighted read is an example of a compact auxiliary label, not twelve physical gap reads. All claims concern reconstruction from named residues and a terminal fence, not certifying which sites are prime from the residues themselves.

## Segmented sieve verification

```js
const start=159999997,end=160100000, composite=new Uint8Array(end-start+1);
for(let p=2;p*p<=end;p++){
 let isPrime=true;
 for(let d=2;d*d<=p;d++)if(p%d===0){isPrime=false;break}
 if(!isPrime)continue;
 for(let k=Math.max(p*p,Math.ceil(start/p)*p);k<=end;k+=p)composite[k-start]=1;
}
const p=[];
for(let j=0;j<composite.length&&p.length<4081;j++)if(!composite[j])p.push(start+j);
const gaps=p.slice(1).map((x,i)=>(x-p[i])/2);
if(p[0]!==start||p[4080]!==160076647||gaps[726]!==75)throw Error("anchor");
if(gaps.filter(x=>x>62).length!==1)throw Error("runner up");
for(const m of [63,65,67,69,71,73]){
 if(gaps.reduce((a,g)=>a+Math.floor((g-1)/m),0)!==1)throw Error(m);
}
```
