# Actual 6/12 prime collars through a billion: an eight-gap record and a real trace alias

The [5–7–11 wheel](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) allows thirteen gaps after the initial 4, and the [fixed-trace inverse Pascal screen](https://github.com/eliottcassidy2000/math/blob/e6dd3581c0bf12d3c39f1bcf037396d63549b012/research/gilbreath-inverse-pascal-fixed-trace-wheel-state.md) distinguishes a marked collar that begins with 6 from a general collar whose first gap can be 12. The actual consecutive-prime census now reaches 10^9 and demonstrates two different ways those marks matter.

## Exact finite results

Represent 6 and 12 by digits 1 and 2. In all consecutive-prime blocks ending at or before 10^9, after a gap of 4:

| Filter | Longest subsequent word | Occurrences at that length | Distinct words |
|---|---:|---:|---:|
| No condition on first 6/12 gap | 8 | 1 | 1 |
| Marked collar: first subsequent gap must be 6 | 7 | 5 | 4 |

The unique length-eight block is **41,667,343 through 41,667,419**, word **22111212**. It begins with 12 and therefore does not extend the marked collar. The five maximal marked occurrences are:

| Start | End | Word | Wall bit trace |
|---:|---:|---|---|
| 16,949,059 | 16,949,129 | 1212221 | 0101010 |
| 126,218,857 | 126,218,927 | 1222121 | 0101010 |
| 306,320,737 | 306,320,801 | 1112212 | 0001010 |
| 379,748,077 | 379,748,153 | 1222122 | 0101010 |
| 518,430,127 | 518,430,197 | 1222121 | 0101010 |

The resulting traces are computed by feeding these *actual local prime gap blocks* to the marked odd-anchor wall test. They are not asserted to be outputs of the triangle whose actual first input is the prime 2.

This gives an exact real-prime alias, not just a wheel alias. The first two marked blocks have the same wall trace **and** the same multiset of gaps, including the initial 4. They have the same span 70. But their companion driver words are respectively (4,2,4,4,4,2,4,2) and (4,2,4,2,4,4,4,2). The free bit immediately following a height-3 visit is physically different, despite the wall and unordered gap ledger agreeing. The third distinct preimage (1222122) even changes the span while keeping the trace.

The counts by subsequent length 1 through 8 are, without the first-gap mark,
     
    765178, 129554, 20013, 3439, 534, 64, 10, 1

and with it,
     
    513062, 90047, 14071, 2135, 353, 43, 5, 0.

Each is a count of all matching prefixes, not merely maximal runs. For comparison, the 5–7–11–13 wheel allows 25 unrestricted words at length 7 and 30 at length 8; the ten observed length-seven instances use nine distinct words, while the only observed length-eight word is unmarked. The wheel admits residues, not actual occurrences.

## Replay

The segmented sieve carries the previous prime and active collar across segment boundaries, so it neither misses nor inserts a prime at a segment cut. Its base sieve reaches sqrt(10^9). The two first marked prime words with the same trace and same gap multiset are certified by the same complete census.

```js
function run(L){const lim=Math.floor(Math.sqrt(L)), B=new Uint8Array(lim+1), ps=[];for(let p=2;p<=lim;p++)if(!B[p]){ps.push(p);for(let j=p*p;j<=lim;j+=p)B[j]=1;}
const cats=[{},{}],max=[0,0],count=[0,0],long=[[],[]];let last=2,begin=0,word="";
function record(p){if(!word.length)return;for(let k=0;k<2;k++){if(k&&word[0]!=="1")continue;
const n=word.length;count[k]++;cats[k][n]??={};if(!cats[k][n][word])cats[k][n][word]=[0,begin,p];cats[k][n][word][0]++;
if(n>max[k]){max[k]=n;long[k]=[];}if(n===max[k]&&long[k].length<100)long[k].push([begin,p,word]);}}
for(let lo=3;lo<=L;lo+=2*524288){const hi=Math.min(L,lo+2*524288-2),n=((hi-lo)>>1)+1,C=new Uint8Array(n);
for(let i=1;i<ps.length;i++){const p=ps[i];if(p*p>hi)break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(!(j&1))j+=p;for(let t=(j-lo)>>1;t<n;t+=p)C[t]=1;}
for(let i=0;i<n;i++)if(!C[i]){const p=lo+2*i,d=p-last;if(d===4){begin=last;word="";}else if(begin&&(d===6||d===12)){word+=d/6;record(p);}else{begin=0;word="";}last=p;}
}
return {L,max,count,long,cats};}
function trace(w){let z=0,s="";for(let i=1;i<=w.length;i++){let b=0;for(let j=1;j<=i;j++)if((i&j)===j)b^=Number(w[j-1])-1;z=b*(1-z);s+=z;}return s;}
const r=run(1000000000);
if(JSON.stringify(r.max)!=="[8,7]"||r.count.join()!=="918793,619716")throw Error("max or total");
const A=Object.entries(r.cats[0][8]);
if(JSON.stringify(A)!=='[["22111212",[1,41667343,41667419]]]')throw Error("eight");
const marked=r.cats[1][7];
if(Object.keys(marked).length!==4||marked["1222121"][0]!==2)throw Error("seven");
if(trace("1212221")!=="0101010"||trace("1222121")!=="0101010"||trace("1222122")!=="0101010")throw Error("trace");
```

The known theoretical upper bound for this necessary wheel remains thirteen. The census does not show whether a marked eight-gap collar ever occurs later, and it is not a bound on the leading Gilbreath wall.
