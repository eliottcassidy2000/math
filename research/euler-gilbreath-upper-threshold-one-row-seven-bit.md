# One row-seven bit suffices for the upper-threshold Gilbreath startup

Keep the [one upper-bound bit](https://github.com/eliottcassidy2000/math/blob/d7d9408cbfc2f941c2c34be798e714842774d9de/research/hadamard-gilbreath-one-upper-bit-no-primality.md) that the fifth endpoint is below 32, the source residues, cap 36, and the first **six** full off-wall color rows. Instead of supplying all of row seven for the startup, supply exactly one bit. There are **four** such successful addresses: at append **33** or **36**, either nonparity bit (mask 2 or 4) of the depth-seven entry. These are the only single-bit choices in row seven through append 84. No wheel arithmetic or actual endpoint valuation beyond the threshold is needed.

Track each right-edge diagonal, the running sum through the fifth cut, and the historical bad-wall flag. For each such state carry only the inclusion-minimal masks of disagreements with the *actual* row-seven bits along its incoming histories. If A⊆B then any future continuation of B makes a mask containing the continuation of A, so dominance pruning is exact. At append 84 take the inclusion-minimal masks over all states with the bad flag. Their family is a **singleton** whose sole mask consists exactly of those four bits. Consequently supplying any one eliminates all failing histories; there is a failing history agreeing with every other bit in the row-seven menu. No supplied bit leaves 226 failing final states.

This improves only the startup portion: the separate published verifier of the entire binary row 83 still uses eight off-wall rows, and no shortcut to that global reset is asserted here.

Replay: keep `primePanel`, `actual` and `step` from the threshold-bit note, remove its old check routines and append:
~~~js

function masks(picks,H=6){
 const last=5, D=83;let A=[],live=[{d:[],p:3,bad:false,m:0n}];
 for(let n=1;n<=84;n++){
  A=step(A,actual[n-1]);let N=new Map();
  for(const {d,p,bad,m} of live)for(let u=A[0]%8||8;u<=36;u+=8){
   const q=p+2*u;if(n===5&&q>=32)continue;
   const f=step(d,u);if(f.some((v,j)=>j>0&&j<=H&&n!==j+1&&((v^A[j])&7)))continue;
   const b=bad||f.at(-1)>1,mark=n<last?q:0;
   let z=m;
   if(n>8){if((f[7]^A[7])&2)z|=1n<<BigInt(2*(n-9));if((f[7]^A[7])&4)z|=2n<<BigInt(2*(n-9));}
   if(z&picks)continue;
   const key=String.fromCharCode(...f)+"|"+mark+"|"+(+b);
   const set=N.get(key)??[]; if(set.some(x=>(x.m&z)===x.m))continue;
   N.set(key,[...set.filter(x=>(x.m&z)!==z),{d:f,p:mark,bad:b,m:z}]);
  }
  live=[...N.values()].flat();
 }
 let a=[...new Set(live.filter(x=>x.bad).map(x=>x.m))];a.sort((a,b)=>a.toString(2).replace(/0/g,"").length-b.toString(2).replace(/0/g,"").length);
return a.filter((x,i)=>!a.slice(0,i).some(y=>(y&x)===y));
}
const A=masks(0n);if(A.length!==1||A[0]!==0xc3000000000000n)throw Error("startup mask");
~~~
Bit number 2(n−9) represents mask 2 at append n, and the next bit represents mask 4. Wall colors are never measured. This is a finite measured-input result, not a statement about arbitrary or infinite prime gaps.