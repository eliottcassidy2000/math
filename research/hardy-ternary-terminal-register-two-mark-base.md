# Two marked matrices pin both basis changes in the terminal ternary register

The [nine-vertex tournament's terminal group](https://github.com/eliottcassidy2000/math/blob/33b9e7feecf8e8713b87d517fff2b6caebfe6946/research/hardy-ternary-wreath-first-complete-rung-nine.md) has a 12-bit normal matrix register Hom(W,E), with W three-dimensional over F₂ and E the nonsplit four-dimensional GL₃(2)-module containing the old natural submodule U. [Heraclitus's seven orbit classes](https://github.com/eliottcassidy2000/math/blob/77c41ebbbe9916801e1ef5b8b6a5b7fcebb32cdb/research/heraclitus-ternary-wreath-terminal-register-seven-orbits.md) classify a single element. A different observation problem is **how many individually named elements force both independent basis changes to be trivial**. The exact answer is **two**, even if both elements must lie in the old nine-bit submodule Hom(W,U).

This is a base for the visible quotient action GL₃(2)×GL₃(2), not for the whole terminal group: the additive register and the other complete direct factors already act trivially on these elements. It differs also from Euclid's earlier three individual subgroup marks for the original odd-prime wreath group; these are matrices in the terminal rung.

## Two old rank-two witnesses suffice

A single element cannot suffice: 4,096 register elements are fewer than 28,224 quotient symmetries. For two take the diagonal matrices
```
X=diag(1,0,1),  Y=diag(0,1,1)
```
in the old submodule. A basis change fixing both fixes X+Y as well. These three matrices have the three distinct coordinate lines as kernels and the three coordinate planes as images. The right action therefore fixes each coordinate line, and the left action fixes each coordinate plane in U. Over F₂ there is no remaining nontrivial scaling. The left quotient group acts faithfully on U, so this kills both changes on the full register as well. Geometrically the three nonzero combinations of two binary marks produce a full three-port check.

## Exact pair census

Types I and O below say whether the image is inside or outside U; the digit is rank. For a fixed first element of each type, entries count second elements of each type that make the common stabilizer trivial.

| first / second | 0 | I1 | I2 | I3 | O1 | O2 | O3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| I1 | 0 | 0 | 0 | 0 | 0 | 0 | 1152 |
| I2 | 0 | 0 | 96 | 0 | 0 | 768 | 1920 |
| I3 | 0 | 0 | 0 | 0 | 0 | 840 | 2016 |
| O1 | 0 | 0 | 0 | 0 | 0 | 504 | 2016 |
| O2 | 0 | 0 | 192 | 120 | 24 | 936 | 2256 |
| O3 | 0 | 24 | 240 | 144 | 48 | 1128 | 2304 |

Multiplying rows by their orbit sizes gives 14,789,376 successful ordered pairs, or 524 free orbits. Exactly 28,224 of those ordered pairs are entirely old, forming one free orbit: the displayed witness is canonical up to joint basis change. In particular two full-rank old matrices *never* work, despite carrying more rank than the successful pair. Directly, one full-rank matrix identifies the legs, and the other leaves the nontrivial centralizer of an invertible relative matrix (including that relative matrix itself, or the entire group if it is identity).

The enumerator reconstructs the nonsplit cocycle on the two generators (values 0 and 4), checks all return edges, and never enumerates the huge terminal group. It uses the two abstract quotient factors and seven stabilizers.
```js
console.log((()=>{

const id=0x111,g=[0x62,id^8],A=(m,v)=>[0,1,2].reduce((s,i)=>s^((v>>i&1)?(m>>(3*i)&7):0),0);
const mul=(a,b)=>[0,1,2].reduce((w,i)=>w|(A(a,b>>(3*i)&7)<<(3*i)),0);
const shots=[0,4],gl=[[id,0]],seen=new Map(gl);
for(const [h,f] of gl)for(let j=0;j<2;j++){const m=mul(g[j],h),z=A(g[j],f)^shots[j];if(!seen.has(m)){seen.set(m,z);gl.push([m,z]);}else if(seen.get(m)!==z)throw Error("cocycle");}
const col=(x,i)=>x>>(4*i)&15, put=(a,b,c)=>a|(b<<4)|(c<<8);
function act([m,t],[r],x){
 const b=[0,1,2].map(i=>{const q=col(x,i);return A(m,q&7)^((q&8)?8^t:0)});
 const k=j=>[0,1,2].reduce((s,i)=>s^((r>>(3*j+i)&1)?b[i]:0),0);
 return put(k(0),k(1),k(2));
}
const X=Array.from({length:4096},(_,i)=>i),nonzero=[1,2,3,4,5,6,7];
function typ(x){let s=new Set([0]);for(let i=0;i<3;i++)for(const y of [...s])s.add(y^col(x,i));return Math.log2(s.size)+ (x&0x888?4:0);}
const visited=new Set(), reps=[];
for(const x of X)if(!visited.has(x)){
 let stab=[],orb=new Set;for(const m of gl)for(const r of gl){let y=act(m,r,x);orb.add(y);if(x===y)stab.push([m,r]);}
 orb.forEach(y=>visited.add(y));reps.push([x,orb.size,stab,typ(x)]);
}
const out=[];
for(const [x,n,st,k] of reps){
 const bins=Array(8).fill(0),wit=Array(8).fill(null);
 for(const y of X) if(st.every(([m,r])=>m[0]===id&&r[0]===id||act(m,r,y)!==y)){bins[typ(y)]++;wit[typ(y)]??=y;}
 out.push({x,n,k,bins,wit});
}
return out.sort((a,b)=>a.k-b.k);
})())
```
