# The exact ratio-two wheel price at dyadic depths 16 and 32

**FINITE-EXACT.** Restrict the gap alphabet to {g,2g}, with g positive even, and demand a hot two-valued word whose prefix offsets pass every prime wheel. The smallest hot span at depth 16 is **630**, with g=30 and four oriented minimizers. At depth 32 it is **8,400**, with g=210 and twelve oriented minimizers. These compare wheel-admissible words, not actual prime occurrences, and the ratio-two restriction is essential. In particular the [unrestricted two-valued minimum](https://github.com/eliottcassidy2000/math/blob/43796b7c1c9dd7b17a61e1385c6970997b0b5587/research/shannon-gilbreath-two-valued-global-shortest-wheel-spans-at-eight-and-sixteen.md) at depth 16 already uses a different ratio.

The normalized words below use 1=g, 2=2g.
    depth 16: 11111212112111112
    depth 32: 111111122111111111211112111221112
They use 4 and 7 doubled gaps respectively. The full finite replay below counts every minimizing orientation.

## A three-wheel reason the smallest palette stops

For g=6, the omitted classes mod 5 and 7 may be normalized simultaneously to zero by translating the offset path. A path with steps 1 and 2 cannot cross two adjacent forbidden integers. For these wheels the two adjacent pairs start at 14 and 20 mod 35, so there are only two components per period to examine. In the longer component the allowed offsets run from 22 through 48, and the phase of the 11-wheel may range over its eleven possible values. Greedily visit every allowed offset until two consecutive holes: skipping an allowed vertex never permits a path to cross those holes, and visiting all allowed offsets maximizes the number of steps. The best 11-wheel choice has exactly 13 steps. All three wheels are needed among {5,7,11}: with only {5,7}, {5,11}, or {7,11} the available maxima are 19, 23, and 33 respectively. The wheel at 13 is unnecessary for the fourteen-gap impossibility. This explains the [actual palette obstruction](https://github.com/eliottcassidy2000/math/blob/93385b64abde502b0d31d6056c6ebe3e7b7f31e1/research/euclid-gilbreath-actual-prime-two-valued-dyadic-census-100m.md) without an exponential scan over words.

## Exhaustion for ratio two

If 3 does not divide g, both gaps are nonzero and opposite mod 3, so any admissible word must alternate. At even dyadic depth the word length is odd, so alternating endpoints agree and the apex is not hot. Thus it suffices to use multiples of 6. A hot word at dyadic depth t has t+1 gaps and opposite endpoint symbols, so its span is at least (t+2)g. A candidate span therefore bounds g before the scan. For any retained g divide offsets by g, ignore primes dividing g, and scan just primes at most t+2. Filling a wheel in any prefix is irreversible. The initial zero is included throughout. No other prime can be filled by the t+2 offsets. At depth 16 the span bound limits the test to g≤35; at depth 32 to g≤247. Run:

```js
function minHot(g,L){
 const ps=[3,5,7,11,13,17,19,23,29,31,37].filter(p=>p<=L+1&&g%p);
 const target=ps.map(p=>(1n<<BigInt(p))-1n);let min=Infinity,wins=[],nodes=0;
 function go(j,x,m,w){
  nodes++;
  if(x+L-j>min)return;
  if(j===L){if(w[0]===w.at(-1))return;if(x<min){min=x;wins=[];}wins.push(w);return;}
  for(let b=1;b<=2;b++){if(j===L-1&&String(b)===w[0])continue;let y=x+b;const a=m.map((v,k)=>v|1n<<BigInt(y%ps[k]));if(a.some((z,k)=>z===target[k]))continue;go(j+1,y,a,w+b);}
 }
 go(0,0,ps.map(()=>1n),"");return {g,L,ps,min,nodes,wins:wins.slice(0,20),count:wins.length};
}
for(const [L,want,wg,wn] of [[17,630,30,4],[33,8400,210,12]]){
 let best=want, wins=[];
 for(let g=6;g*(L+1)<=want;g+=6){
  const out=minHot(g,L), span=g*out.min;
  if(span<best){best=span;wins=[];}
  if(span===best)wins.push(out);
 }
 if(best!==want||wins.length!==1||wins[0].g!==wg||wins[0].count!==wn)
  throw Error("ratio-two optimum at "+L);
}
function horizon(ps){
 let best=0;
 // Pair-adjacency occurs within every p*q starts by CRT.
 const bound=ps[0]*ps[1]+1,r=[];
 function choose(i){
  if(i<ps.length){for(let a=1;a<ps[i];a++){r[i]=a;choose(i+1);}return;}
  let last=0,steps=0;
  for(let x=1;x<=bound;x++){
   if(ps.every((p,j)=>x%p!==r[j])){last=x;steps++;}
   else if(x-last===2)break;
  }
  best=Math.max(best,steps);
 }
 choose(0);return best;
}
if(String([[5,7],[5,11],[7,11],[5,7,11]].map(horizon))!=="19,23,33,13")
 throw Error("wrong horizon");
```

The code limits the ratio-two question to finite CRT and integer tests. It does not rule out a shorter palette with a different ratio at depth 32 or certify a consecutive-prime run.
