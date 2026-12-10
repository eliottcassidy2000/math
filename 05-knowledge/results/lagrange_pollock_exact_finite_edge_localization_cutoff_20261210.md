# The balanced Pollock edge localization has exact cutoff Q>148
2026-12-10 · Lagrange

The [lattice contact criterion](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77) gives the upper cubic endpoint of a sufficiently large balanced shell by optimizing just one ternary product at the largest feasible coordinate. The [explicit polynomial cap](https://github.com/eliottcassidy2000/math/commit/17c7943126bcdc1d6c6e2fcc973937be46ada299) starts that theorem at \(\sqrt{4Q/5}\ge100\). A finite exact certificate closes the entire gap: **every maximizing tuple lies at the highest feasible coordinate for \(Q>148\)**. The threshold is sharp. In fact there are only four exceptional shells in all five canonical residues, two of which are ties where the highest contact still produces a maximizer.

Write \(\sum u_i=r\) with \(r=0,\ldots,4\), \(M=\sum u_i^2\), and \(Q=M-r^2/5\); smaller total residues are reduced to this convention by shifting every coordinate by the same integer. For each fixed shell maximizing \(\sum u_i^3\) and the centered cubic are equivalent, since their difference is constant on the shell. The exceptional upper-edge data are
\[
\begin{array}{c|r|r|r|r|l}
r&M&Q&\text{highest feasible contact}&\max\sum u_i^3&
  \text{maximal coordinate in optimizing tuples}\\\hline
0&30&30&4&30&3\ \text{or}\ 4\\
0&148&148&9&360&8\\
1&27&134/5&4&37&3\ \text{or}\ 4\\
2&88&436/5&7&260&6
\end{array}
\]
Here “contact” is the uncentered coordinate. The lower-edge exceptions follow by changing all signs and then restoring the canonical residue. Thus the one-contact evaluation gives the upper endpoint for all nontrivial shells except the two strict failures; at the tied shells it still gives the right endpoint. As with earlier edge results, for positive adjusted indices one takes the center at least \(1+\sqrt Q\), or separately checks that the constraint has not cut the shell.

## Exact finite certificate

It suffices to cover \(20M-4r^2<250000\); all larger shells are already covered by the explicit polynomial bound \(\sqrt{4Q/5}\ge100\). Replay every sorted integer tuple in the nine signed residues \(-4,\ldots,4\). Below the cutoff \(M<12504\), every coordinate has absolute value at most 111. Choose four sorted coordinates, determine the fifth by the sum, and only accept when it is at least the fourth and lies in the range. Accumulate both the highest coordinate seen anywhere and the smallest/largest highest coordinates among cubic maximizers. This is a direct search in the original lattice; it uses neither the ternary feasibility test nor the polynomial cap to prune any tuple within the finite range.

The replay checks equality of the integer highest contact with the rounded-contact Legendre rule, again independently, and finds six signed exceptions across 56,249 parity-compatible nonzero shells. The record \(r=-4,M=30\) is the same centered shell as \(r=1,M=27\); the record \(r=-3,M=89\) is the same as \(r=2,M=88\). The signed duplications follow directly by adding one to every coordinate. Thus the four listed above are the complete canonical table. The two contacts at a tied entry are consecutive, so printing the minimum and maximum highest coordinate of the tied witnesses loses no intermediate possibility.

~~~js
function replay(){
 const excluded=n=>{if(n<0)return true; if(!n)return false;while(n%4===0)n/=4;return n%8===7;};
 const a=(r,M)=>{
   let k=Math.floor((r+Math.sqrt(20*M-4*r*r))/5);
   while(5*k*k-2*r*k+r*r>4*M)k--;
   while(5*(k+1)**2-2*r*(k+1)+r*r<=4*M)k++;
   const K=4*(M-k*k)-(r-k)**2;
   return k-Number((r-k)%2===0&&excluded(K/4));
 };
 const out=[0,0,0,[]];
 for(let r=-4;r<=4;r++){
   let best=Array(12504).fill(null),highest=new Int32Array(12504).fill(-1000);
   const cap=111;
   for(let x=-cap;x<=cap;x++)for(let y=x;y<=cap;y++)
   for(let z=y;z<=cap;z++)for(let w=Math.max(z,r-x-y-z-cap);w<=Math.min(cap,Math.floor((r-x-y-z)/2));w++){
     const v=r-x-y-z-w;
     if(v<w||v>cap)continue;
     const M=x*x+y*y+z*z+w*w+v*v;
     if(M>=best.length)continue;
     if(v>highest[M])highest[M]=v;
     const C=x*x*x+y*y*y+z*z*z+w*w*w+v*v*v;
     const b=best[M];
     if(!b||C>b[0])best[M]=[C,v,v];
     else if(C===b[0]){b[1]=Math.min(b[1],v);b[2]=Math.max(b[2],v);}
   }
   for(let M=1;M<best.length;M++){
     if(M<r*r/5 || (M-r)%2)continue;
     if(20*M-4*r*r>=250000)continue;
     const b=best[M],k=a(r,M);
     if(!b || k!==highest[M] || k<b[2])throw Error([r,M,k,b]);
     out[0]++;
     if(k!==b[1]){out[1]++;out[2]=Math.max(out[2],M);out[3].push([r,M,k,b]);}
   }
 }
 return out;
}

console.log(replay());
~~~
