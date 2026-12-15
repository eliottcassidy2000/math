# The mixed-collar height bit survives a left slide, but the right slide is cold

Start from [Euler's shared collar](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) in the actual 248-gap cluster. Coordinates below are **start offsets within the depth-172 row**, whose entries themselves use ending-rank coordinates relative to the anchor \(k\) at prime 191913031. Independently regenerate offsets 36–65, and toggle every 0/4 entry independently. The resulting 16,384 rows are a synthetic residue/cap fiber; only the untoggled row is claimed to be actual.

The two parents of each depth-190 child are width-18 windows of that supplied row, starting one site apart. For **every** completion there is only one variable parent height \(Q\) in this entire strip, occurring twice. At depth 189 the thirteen width-18 apexes at starts 36 through 48 are exactly
\[
 (2,2,2,Q,2,0,2,Q,2,0,2,0,2),
 \qquad Q(a+2b+4c)=(10,6,2,2,6,2,6,2),
\]
where \(a,b,c\) toggle the physical cells at offsets 44,48,50. The equality of the two copies of \(Q\) holds on the whole jointly varied strip, not only on the actual row. Thus:

| Child start | Two parents | Child |
|---:|---|---:|
| 38 or 42 | \(2,Q\) | \(Q-2\) |
| 39 or 43 | \(Q,2\) | \(Q-2\) |
| 44 | \(2,0\) | 2 |

At the original cut 43, \(Q=6\) and \(Q=10\) differ in child safety. Sliding left to 42 merely exchanges the parents and preserves the exact child response. Sliding right to 44 destroys the distinction: the two completions with no flip and only \(a\) flipped give \((10,2)\) and \((6,2)\) at cut 43, but **both give \((2,0)\)** after the slide to 44. This doesn't say the distinguishing read returns the same bit. It says the new cut's parents no longer use it. A blind reuse of the old cap verdict reports a false breach on the actual row at cut 44. At depth 190 the safety predicate is one common function of the same three bits at all four starts; the other eight children in the recorded strip are fixed and safe.

Under the promise \(Q\in\{6,10\}\), the unique fixed parity flag that distinguishes those two heights on the whole fiber is \(a\oplus c\). The three active differences from the unique height-10 word to a height-6 word are \(1,4,6\) in the bit coding above, forcing this flag. Outside that promise one still needs the cap verdict or an equivalent guard; the flag cannot decide the height-10 singleton alone. The full vector of twelve depth-190 cap verdicts takes **exactly three adaptive XORs** in worst case, not three per hot cut, since it includes that singleton. If only the right-shifted cut 44 is requested, it needs zero reads in this supplied-fiber model.

Following only complete descendants inside the recorded strip, \(Q=6\) goes cold immediately and \(Q=2\) is always cold. For \(Q=10\) the counts of hot cells at depths 189 through 199 are \(2,4,4,8,1,2,1,2,1,2,0\). This restricted triangle is not a claim about descendants whose inputs extend outside offsets 36–65. [Littlewood's arbitrary continuation test](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) shows why the three-valued state cannot be asserted sufficient for other appended values.

The [fixed-endpoint collar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) suggested holding physical toggles fixed when moving the boundary rather than redefining the local bits at each cut. The [prefix-cut comparison](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md) suggested keeping a label for the displaced interface. The [Hesse secant bank](https://github.com/eliottcassidy2000/math/blob/4fa57b776d5b3b66393802418319f76b17310e02/research/project11_q4_hesse_chart_seven_secant_rigidity.md) is a separate example where equal read counts can hide different marked information.

## Standalone replay (Node or ordinary JavaScript)

~~~js
const P=191913031,lo=P-12000,hi=P+12000,flag=new Uint8Array(hi-lo+1);for(let d=2;d*d<=hi;d++){let prime=true;for(let j=2;j*j<=d;j++)if(d%j===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)flag[k-lo]=1;}const ps=[];for(let i=lo;i<=hi;i++)if(!flag[i-lo])ps.push(i);let z=ps.indexOf(P),x=ps.slice();const fold=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));for(let i=0;i<172;i++)x=fold(x);const y=x.slice(z-172+32,z-172+82);const apex=x=>{while(x.length>1)x=fold(x);return x[0];};
const off=36,base=y.slice(4,34);
const expected=[2,0,2,2,24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0];
if(String(base)!==String(expected))throw Error("prime strip");
const I=base.flatMap((v,i)=>v===0||v===4?[i]:[]);
for(let u=0;u<2**I.length;u++){
 const b=base.slice();I.forEach((i,j)=>{if(u>>j&1)b[i]=4-b[i]});
 const a=[44,48,50].reduce((z,t,i)=>z+((u>>I.indexOf(t-off)&1)<<i),0);
 const Q=[10,6,2,2,6,2,6,2][a],want=[2,2,2,Q,2,0,2,Q,2,0,2,0,2];
 const got=want.map((_,i)=>apex(b.slice(i,i+18)));
 if(String(want)!==String(got))throw Error(u);
}
for(const Q of [2,6,10]){
 let b=[2,2,2,Q,2,0,2,Q,2,0,2,0,2], counts=[];
 while(b.length){counts.push(b.filter(x=>x>4).length);b=fold(b);}
 console.log({Q,counts});
}
console.log(2**I.length);
~~~
