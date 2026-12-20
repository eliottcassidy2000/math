# Row-110 coarse bank: group up to four neighboring uncertain magnitudes

This combines [Littlewood's solitary disappearing patches](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md), [Euclid's adaptive eight-gap groups](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md), and [our paired-sum support bank](https://github.com/eliottcassidy2000/math/blob/af87fc1e6f5ec10b9ea7b3ff0e0796e327afd10e/research/shannon-gilbreath-row110-adaptive-pair-sum-support-packing.md). Group adjacent candidate uncertainties before checking separation between their actual change supports. Within each group enumerate all allowed choices, but the supports between distinct groups need only remain disjoint and nonadjacent, not their full geometric cones.

On the 262,144-gap prime prefix through 3,681,151, this gives **83,282 raw magnitudes** represented just by a band of four consecutive positive integers and their parity. All 2^83282 simultaneous independent choices preserve the leading wall through row 110, the odd-index binary lane and cap 2. The exact same parity lane enters Heraclitus's [backward quota transfer](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md), giving a fully binary row by 128.

Using the older palette which keeps 1 and 2 exact and starts the four-wide bins at 3 instead of 1, the corresponding count is **77,105** genuinely uncertain raw magnitudes. (49,779 sites are fixed by their old color, as reported in the prior collision-free certificate.) The old palette needs 135,260 additional exact magnitudes. These are selected offline from the known prime data, not an online strategy for deciding which values to read.

## Finite group criterion

At each step, take the next at most K eligible raw indices whose span is at most 12, largest group first. Check all nonbaseline combinations of their independent two-value palettes using exact local difference rows. Collect the union of the sites that change. Require that this union does not touch any prior group's union support at equal depth: specifically before row110, no changed site may share a gate with a changed site from another group, so sites must be separated by at least two index units; at row110 disjointness alone suffices. Also check the leading wall and seed cap on every variant. If a group fails, try a shorter group; if all fail, keep that raw value exact. This provides K-independent packing, not an assertion of optimality.

By induction, any joint completion agrees at each site with its one isolated group trajectory or with the baseline, since a gate has at most one group's changed parents. All within-group interactions are covered exactly by the enumeration. Thus the number of joint completions is the product, not the sum, of the independent group choices. One does not need pair-sum reads for these banks.

The verifier uses the lower representative of each supplied band as baseline and repeats each local group comparison. It is given only the exact retained values, each widened site's band/parity, and the group mask. This eliminates the hidden exact magnitudes from verification, even though they were available to design the mask. Every reported bank passed the canonical-baseline check. In the replay the prime sieve merely constructs the input read record.

## Exact outputs

|Palette starts|Max group size|Genuinely unread|Group counts 1,2,3,4|
|---|---:|---:|---|
|3 (1,2 exact)|2|53590|7618, 22986, 0, 0|
|3 (1,2 exact)|3|66740|7109, 1590, 18817, 0|
|3 (1,2 exact)|4|77105|6768, 1561, 681, 16293|
|1|2|58687|12201, 23243, 0, 0|
|1|3|72318|11580, 2175, 18796, 0|
|1|4|83282|11046, 2087, 902, 16339|

The row110 seed may vary in its opposing cap-2 lane, so these are cap-and-parity seed certificates, not claims of identical entire seed row. The stronger exact-seed criterion requires each isolated group's changed support to vanish by row110.

```js

function grouped(N,d,K,palette='old'){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1}
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
 let C=[];for(let j=0;j<N;j++){let x=raw[j];if(palette==='old'&&x<3)continue;let lo=palette==='old'?3+4*Math.floor((x-3)/4)+((x-3)&1):1+4*Math.floor((x-1)/4)+((x-1)&1);C.push([j,x===lo?x+2:x-2])}
 function makeRows(raw){
 const row=[raw];for(let t=1;t<=d;t++){let a=row[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);row.push(b)}
 if(row.some(a=>a[0]>1))throw Error('wall');const seed=row[d],lane=seed.some((x,i)=>i%2===0&&x>1)?1:0;if(seed.some((x,i)=>x>(i%2===lane?1:2)))throw Error('seed');return [row,lane];
 }
 let [row,lane]=makeRows(raw),used=row.map(a=>new Uint8Array(a.length)),groups=[],seen=0,nh=0;
 function sim(G,row,used,lane){
 let l0=G[0][0],r0=G.at(-1)[0],marks=[],x=new Uint8Array(d+r0-l0+3),y=x.slice(),last=0;
 for(let mask=1;mask<1<<G.length;mask++){let L=l0,R=r0;x.set(row[0].subarray(L,R+1));for(let k=0;k<G.length;k++)if(mask>>k&1)x[G[k][0]-L]=G[k][1];
 let t=0;
 for(;t<=d;t++){const a=row[t],h=used[t],n=a.length;let l=R+1,r=L-1;
 for(let i=L;i<=R;i++)if(x[i-L]!==a[i]){
 if(h[i]||t<d&&(i>0&&h[i-1]||i+1<n&&h[i+1]))return null;
 if(i===0&&x[i-L]>1||t===d&&x[i-L]>(i%2===lane?1:2))return null;
 marks.push(t*N+i);l=Math.min(l,i);r=Math.max(r,i);
 }
 if(l>r||t===d)break;let nL=Math.max(0,l-1),nR=Math.min(n-2,r);
 if(nL>nR)break;
 for(let i=nL;i<=nR;i++){let z=i<L||i>R?a[i]:x[i-L],z1=i+1<L||i+1>R?a[i+1]:x[i+1-L];y[i-nL]=Math.abs(z-z1)}
 [x,y]=[y,x];L=nL;R=nR;
 }last=Math.max(last,t);
 }return {marks,last};
 }
 const mark=(v,used)=>{for(let w of v.marks)used[Math.floor(w/N)][w%N]=1;}
 for(let i=0;i<C.length;){let k=Math.min(K,C.length-i),picked=false;while(k>0){let G=C.slice(i,i+k);if(G.at(-1)[0]-G[0][0]>12){k--;continue}
 let v=sim(G,row,used,lane);
 if(v){mark(v,used);groups.push(G.map(q=>q[0]));seen+=k;nh=Math.max(nh,v.last);i+=k;picked=true;break}k--}
 if(!picked)i++;
 }
 // Verify from canonical lower representatives, no exact hidden magnitude used in this replay.
 const lows=raw.slice(),HI=new Map();
 for(const G of groups)for(let j of G){let x=raw[j],z=palette==='old'?3+4*Math.floor((x-3)/4)+((x-3)&1):1+4*Math.floor((x-1)/4)+((x-1)&1);lows[j]=z;HI.set(j,z+2)}
 [row,lane]=makeRows(lows);used=row.map(a=>new Uint8Array(a.length));let max=0;
 for(const G of groups){let v=sim(G.map(j=>[j,HI.get(j)]),row,used,lane);if(!v)throw Error('verify');mark(v,used);max=Math.max(max,v.last)}
 let hist={};for(const G of groups)hist[G.length]=(hist[G.length]||0)+1;
 return {N,d,K,palette,prime:P.at(-1),lane,seen,hist,nh,max,groups};
}

for(let p of ["old","new"])for(let k of [2,3,4]){let r=grouped(262144,110,k,p);console.log([r.palette,r.K,r.seen,r.hist,r.lane,r.prime]);}
```

The numerical gain is strictly over the solitary 35,000–41,000 bands, and over the old eight-gap packing's conservative delay spacing. The exact combinatorial structure is an independent-patch packing in a time-dependent support graph. It still leaves many exact raw readings; the proof is not an indefinite seed-formation theorem.
