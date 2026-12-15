# Beyond 3×5×7: only powers of 3 survive at prime widths above 139

Extends Hadamard's [105-wheel obstruction](https://github.com/eliottcassidy2000/math/commit/9b021663404007616747380e3915ac5fe364ef9e) and [165-wheel refinement](https://github.com/eliottcassidy2000/math/commit/0e11637f5c835e1a3076e8d9e3a5d3586382051f). For parameter q≥140, if a complete sharp tent has every prime label above 13, its scale s is divisible by 3, by 35, by 55, or by 1001. In particular, if s is a prime power, it is a power of 3. This is necessary only.

## Quotient and exhaustive certificates

For each truncated wheel D, consider a unit scale, gcd(s,D)=1. Divide every label by 2s, and every half-gap by s, modulo D. Let x be the most recent label and g the most recent half-gap in these coordinates. All labels must be units; the transition for increment magnitude t is (x,g)→(x+g±t,g±t), rejecting a new nonunit label. This eliminates both the unknown initial half-gap and the normalized scale from the state. Initially enumerate x0 a unit and g arbitrary; keep (x0+2g,g) if x0+g and x0+2g are units (the two equal first half-gaps). The remaining steps are 1,…,q,q,…,1,0. This quotient is exact for the local existence problem: any surviving residue walk chooses integer signs, and one can add a sufficiently large multiple of D to the first half-gap to ensure positivity everywhere. It says nothing about prime lifting.

|D|First empty rising prefix|Largest parameter having a complete local walk|
|---|---:|---:|
|105|37|31|
|165|52|50|
|195=3·5·13|144|134|
|231=3·7·11|143|139|

If 3 does not divide s, avoiding the empty 105,165,195,231 wheels requires s to meet all four sets {5,7},{5,11},{5,13},{7,11}. Their minimal hitting sets are {5,7}, {5,11}, {7,11,13}. The last column is exact for each listed truncated wheel alone, not claimed sharp for the combined necessary divisibility conclusion. For prime parameters the conclusion begins at q=149, so at gaps width 301 or larger in that prime-parameter family.

```js
function replay(D, max, full=true) {
 const mod=x=>(x%D+D)%D, unit=new Uint8Array(D);
 for(let x=0;x<D;x++){let a=x,b=D;while(b)[a,b]=[b,a%b];unit[x]=+(a===1)}
 const step=(S,t)=>{const A=new Set();for(const k of S){const g=k%D,x=(k/D)|0;
   const a=mod(g-t),b=mod(g+t),y=(x+a)%D,z=(x+b)%D;
   if(unit[y])A.add(y*D+a);if(unit[z])A.add(z*D+b);
 }return A;};
 let S=new Set(),last=-1;
 for(let x=0;x<D;x++)if(unit[x])for(let g=0;g<D;g++){
   const y=mod(x+g),z=mod(y+g);
   if(unit[y]&&unit[z])S.add(z*D+g);
 }
 for(let q=0;q<=max;q++){
   if(!S.size)return [q,last];
   if(full){let B=S;for(let t=q;t>=0&&B.size;t--)B=step(B,t);if(B.size)last=q;}
   S=step(S,q+1);
 }
 return [null,last];
}
for(const [D,a,b] of [[105,37,31],[165,52,50],[195,144,134],[231,143,139]]){
 const got=replay(D,a);
 if(String(got)!==String([a,b]))throw Error([D,got]);
}
```
