# Seven cells and six XORs: the middle mixed-fault frontier

In the eleven-site Gilbreath gap-budget menu, allow one wrong physical cell **and** one independently wrong report. The first six-report hardware uses **seven cells**, and there are exactly **six** seven-cell banks with a six-XOR solution. Combining the two other endpoints gives the full fixed-linear Pareto frontier (cells, reports):

    (6,7), (7,6), (13,5).

The endpoints are [six cells / seven XORs](https://github.com/eliottcassidy2000/math/blob/37fef0cd42427d8612e84482845a78eb991e07ad/research/gilbreath-six-cells-seven-xors-simultaneous-faults.md) and [five arbitrary XORs / thirteen cells, with no four-report solution](https://github.com/eliottcassidy2000/math/blob/dea42b942dd8c7d712a07efe5432e6d5f7ac7fde/research/gilbreath-mixed-fault-five-arbitrary-xor-thirteen-cells-sharp.md). A concrete middle witness samples

    (5,0), (5,2), (5,4), (6,0), (6,3), (8,0), (8,1)

in that order and returns six XOR masks

    62, 91, 26, 101, 36, 65

with low-bit-first sample indexing.

## Why the search reduces to subspaces

For each seven-cell bank with raw cross-class distance at least three, let F be the clean cross-class differences plus all errors of weight at most two. A report map L must send every element of F to weight at least three. Write W=F₂⁷∖F. The [public raw replay](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md) gives 331 raw-admissible seven-cell banks; every |W| is at most 30. Unlike at six cells, W need not itself be linear.

For a length-six linear image code of rank k, the inverse images of its words of weight at most two must be wholly in W. A rank k≤2 is impossible since the kernel alone has size ≥32. For k=4,5,6 the image has respectively at least 3,9,21 **nonzero** words of weight at most two. Indeed, use a parity-check matrix with 6−k rows. A zero column gives one weight-one codeword, and every pair of equal columns gives one weight-two codeword. Distributing six columns among the 2^(6−k) possible syndromes gives the stated minima (including the penalty for the zero syndrome). Thus W must have size at least (1+3)·8=32, (1+9)·4=40, or (1+21)·2=44 respectively. These ranks are all impossible.

It follows that the report rank is exactly three, so W must contain a four-dimensional subspace K. That is sufficient too: encode F₂⁷/K into a shortened [6,3,3] binary Hamming code. On the explicit witness, K has basis masks (10,18,36,65), and the quotient coordinate masks are (26,36,65). The six masks above encode the three quotient coordinates, and the actual decoder can test which class is within one cell error after undoing the independent output error.

## Replay

Use D,P,pc from the linked raw replay, where each p[2] is a physical cross-class difference mask. The search below adds basis vectors one at a time and verifies all new subset sums. Unlike a search through report banks, it never considers a candidate linear code at the same time as a sensor bank.

```js
let count=0, maxW=0, winners=[];
for(let s=0;s<1<<15;s++){
 if(pc(s)!==7||P.some(p=>pc(p[2]&s)<3))continue;
 count++;
 const I=D.map((_,i)=>i).filter(i=>s>>i&1);
 const X=P.map(p=>I.reduce((z,i,j)=>z|(((p[2]>>i)&1)<<j),0));
 const F=new Set(X.flatMap(x=>Array.from({length:128},(_,y)=>y)
                                    .filter(y=>pc(y)<=2).map(y=>x^y)));
 const W=Array.from({length:128},(_,y)=>y).filter(y=>!F.has(y));
 maxW=Math.max(maxW,W.length);
 function has4(lo,b,S){
   if(b===4)return true;
   for(let i=lo;i<W.length;i++){
     const a=W[i];if(S.includes(a))continue;
     const newS=S.map(x=>a^x);
     if(newS.every(x=>!F.has(x))&&has4(i+1,b+1,S.concat(newS)))return true;
   }
   return false;
 }
 if(W.length>=16&&has4(0,0,[0]))winners.push(I);
 if(I.join()==="0,2,4,5,8,12,13"){
   const rows=[62,91,26,101,36,65];
   if([...F].some(x=>rows.reduce((a,r)=>a+(pc(x&r)&1),0)<3))throw Error("witness");
 }
}
if(count!==331||maxW!==30||winners.length!==6)throw Error("census");
```

No statement here applies to adaptive or nonlinear output, or to actual prime-gap bounds. The comparison with the Mondrian deletion model is limited: a count of surviving states is not enough. Here the surviving set must contain a linear subspace and the rank excludes larger codes; individual deletions or raw density would not detect that.
