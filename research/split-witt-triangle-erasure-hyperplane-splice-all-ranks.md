# Exact fixed one-erasure triangle banks in every rank

**PROVED for the abstract projective triangle phase register.** Let r>=3 and K=2^r−1−r be the dimension after the linear gauge. The exact number of distinct fixed line probes tolerating one flagged erasure is
`
 K+1  for even r,
 K+2  for odd r.
`
This extends the [optimal rank-four and rank-five banks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0a86e8facf7694a9703510f6e8b350676c831998/sources/split-witt-triangle-phase-higher-rank-erasure-banks.md) and the physical Fano case. It does not supply physical boards at higher rank.

A line is its binary incidence vector on the nonzero points, and the full row span is the kernel of sending each unit point to its original r-bit vector, of dimension K. One fixed erasure requires at least K+1 probes. If K+1 suffice, every deletion leaves an independent basis and the whole bank is a circuit. All relations have even length, by summing all point coordinates (each line has three points). When r is odd K+1 is odd, proving the extra lower bound.

## Rank jump by two: splice three Gray paths into a triangle

Suppose an even rank r has a spanning circuit C. In rank r+2 write H for the old r-space. Write the three other cosets as H+u, H+v and H+u+v. Delete from C a line {a,b,a+b}. In the three new cosets make Hamilton paths starting at u, v, u+v respectively, with endpoint displacements a, b, a+b. Inside a coset, the edge from x to y is the line {x,y,x+y}; it reports the two coset points and their difference in H.

Choose each path by cutting a cyclic reflected Gray code at one edge, then applying a linear change of basis and a translation. The omitted edge can be assigned any prescribed nonzero displacement. The complete Gray cycle has even counts of every basis direction, since it returns to its start and its directions are independent. Thus in the cut path the XOR of the H-point incidence coordinates is precisely the unit point at the endpoint displacement.

Add the two lines linking the three start points and the three end points, respectively. They really are projective lines because the endpoints in each triple sum to zero. In the coordinates outside H every vertex now occurs on exactly two of the new lines. A dependence restricted to those coordinates must take all new lines or none: internal path vertices propagate equality of the two coefficients and the end lines synchronize all three paths. The total sum of all new lines in H is exactly the deleted line, by the Gray parity computation. The old circuit minus that line was independent and its sum also equals the deleted line. Thus there is one dependence on the new bank, comprising the whole bank. There are 3(2^r−1)+2 new lines and one old deletion, a net increase 3·2^r−2=K_(r+2)−K_r, as needed. Rank four seeds all even ranks.

Here the extra two coordinates are essential to this **particular** splice: one coset cycle has an even number of internal H coordinates with odd multiplicity and cannot sum to the three-point incidence of a single old line. The two connector lines across three cosets create the correct odd trace.

## Odd ranks by a single coset cycle

From any optimal even-rank circuit on H, add the lines on a cyclic Gray code through the remaining affine coset in rank r+1. The only projected dependence of the new lines on that coset is their entire cycle. Their full sum is zero, since each H direction is used an even number of times. The old circuit and the new circuit together have rank K_r+2^r−1=K_(r+1), and each line lies in one of those circuits. Thus no line is indispensable and the total size is K_(r+1)+2. At r=3 remove any one line from the full seven-line Fano bank; its distance three gives the required six.

## Replay

Use the cited rank-four seed and the deterministic construction, not a search for circuits at each rank. The script checks every one-erasure puncture through rank nine: 6,12,28,58,122,248,504 bank sizes.

```js
const L4=[[3,13,14],[5,11,14],[1,14,15],[1,10,11],[1,2,3],[5,8,13],[1,12,13],[7,10,13],[7,9,14],[4,8,12],[6,9,15],[2,4,6]];
function rank(lines){
 const B=[];
 for(const L of lines){let x=L.reduce((z,i)=>z^(1n<<BigInt(i-1)),0n);
 while(x){let k=x.toString(2).length-1;if(B[k])x^=B[k];else{B[k]=x;break;}}}
 return B.filter(Boolean).length;
}
const line=(a,b)=>[a,b,a^b].sort((x,y)=>x-y);
function path(r,a){
 const n=1<<r, bit=a&-a;
 function f(x){if(bit!==1 && !!(x&1)!==!!(x&bit))x^=bit|1;
  if(x&bit)x^=a^bit;return x;}
 return Array.from({length:n},(_,j)=>{let z=(n-j)%n; return f(z^(z>>1));});
}
function splice(L,r){
 const n=1<<r,[a,b,c]=L[0], V=[n,2*n,3*n], D=[a,b,c], cross=[];
 for(let j=0;j<3;j++){let P=path(r,D[j]);for(let i=0;i<n-1;i++)cross.push(line(P[i]^V[j],P[i+1]^V[j]));}
 return L.slice(1).concat(cross,[line(n,2*n),line(n^a,2*n^b)]);
}
function upOdd(L,r){
 const n=1<<r,G=i=>i^(i>>1);
 return L.concat(Array.from({length:n},(_,i)=>line(n^G(i),n^G((i+1)%n))));
}
const bank={3:[[1,2,3],[1,4,5],[1,6,7],[2,4,6],[2,5,7],[3,4,7]],4:L4};
for(let r=4;r<=8;r+=2){bank[r+1]=upOdd(bank[r],r);if(r<8)bank[r+2]=splice(bank[r],r);}
for(let r=3;r<=9;r++){
 const K=(1<<r)-1-r,L=bank[r];
 if(L.length!==K+(r%2?2:1) || new Set(L.map(x=>x.join())).size!==L.length
 ||L.some(([a,b,c])=>!a||a>=b||b>=c||c>=(1<<r)||(a^b)!==c)
 ||L.some((_,i)=>rank(L.filter((_,j)=>i!==j))!==K))throw Error(r);
}
console.log(Object.entries(bank).map(([r,L])=>[+r,L.length]));
```

The new construction concerns the restricted triangle query alphabet with all lines available once. It neither claims a physical realization of these higher ranks nor arithmetic gluing.
