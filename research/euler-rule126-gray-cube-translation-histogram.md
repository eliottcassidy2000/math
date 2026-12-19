# Exact translation histogram for a Rule 126 dyadic time cube

The [no-adjacent-strides criterion](https://github.com/eliottcassidy2000/math/blob/d46d8461640822df70dc1528d6269084eef7b77b/research/rule126-gray-time-cubes-independent-bit-spectrum.md) decides whether some translate of a given dyadic cube occurs in the fixed single-seed Rule 126 panel. A nine-state carry reader calculates how many translates have **each exact number of common columns**, without enumerating the translates or corners.

Take stride set $J$ and read the bits of the base offset $d$ from low to high. The cube corners simulate addition of $d$ and $s$, with bit $s_j$ freely 0 or 1 on $J$ and zero elsewhere. Before processing bit $j$, keep:
* $C$, the set of possible carries into that bit;
* $F\subseteq C$, the set of those carries reached by a corner whose previous output bit is 1.

Given the current bit of $d$, compute all output-bit and outgoing-carry pairs across $C$ and the allowed $s_j$. The new $C$ is all outgoing carries and the new $F$ is those reached with current output bit 1. For the old $F$, collect the current output bits: if both 0 and 1 occur, the previous Gray bit has conflicting demands and that translation is invalid. If the new $F$ is nonempty, exactly one new Gray coordinate has been named; increase the polynomial degree by one. The reader begins with $C=\{0\},F=\varnothing$ and rejects overflow at the forced zero sentinel beyond the panel. There are at most $3^2=9$ membership states (each possible carry is absent, in $C$ only, or in both).

The correctness rests on remembering **which carry** had its preceding bit set. For example, knowing that a previous bit was set in *some* corner and that both current bits are possible does not by itself imply conflicting demands: one current bit may be possible only on corners where the previous bit was zero. Induction shows that $C,F$ retain exactly the necessary one-step correlation, since each next stride bit is independent of the previous choices. The [Gray rule](https://github.com/eliottcassidy2000/math/blob/22d846f1debae589c952d40c0b95fc9e687c7808/research/rule126-dual-gray-offset-intersections-all-spatial-moments.md) prescribes a bit precisely at positions where an offset has a 1, with value 1 XOR its following offset bit. Thus surviving paths of degree $k$ count the translates with exactly $2^{m-k}$ common columns. The two possible bits of $d$ add their counts into successor states. Array polynomials give $O(m^2)$ arithmetic operations and $O(m)$ live memory.

For example with $m=8$ and strides $1,4,16$, the successful translation histogram as a function of $k$ is $x^3+4x^4+6x^5+4x^6$, so 15 translates work and just one retains the maximum 32 columns. For strides $1,4,16,64$ it is $x^4+2x^5$. At $J=\varnothing$ it is $(1+x)^m$, since a single offset names just its own set bits. Exhaustive comparison against all corners and translates for all stride sets through width $2^8$ agreed.

~~~js
function trans(m,J){
 const choices=j=>(J>>BigInt(j))&1n?[0,1]:[0];
 let states=new Map([["1,0,0",1n]]);
 for(let j=0;j<=m;j++){
  let next=new Map();
  for(const [key,n] of states){
   const [C,F,k]=key.split(",").map(Number);
   for(const b of j<m?[0,1]:[0]){
    let D=0,G=0,P=0,on=0;
    for(let c=0;c<=1;c++)if(C>>c&1)for(const e of choices(j)){
     let s=b+c+e,x=s&1,t=s>>1;
     D|=1<<t;if(x){on=1;G|=1<<t}if(F>>c&1)P|=1<<x;
    }
    if(P===3 || j===m&&(C!==1||on))continue;
    let a=[D,G,k+on].join(",");next.set(a,(next.get(a)??0n)+n);
   }
  }
  states=next;
 }
 const out=Array(m+1).fill(0n);for(const [key,n] of states)out[+key.split(",")[2]]+=n;return out;
}
console.log(trans(8,21n).map(String));
~~~

This is the fixed public Rule 126 orbit, not the Rule 30 prize sequence or a model of actual prime gaps.
