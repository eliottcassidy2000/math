# The ten-cube saturation optimum is one orbit, with a gap after eight contacts

The [exact ten-cube frontier](https://github.com/eliottcassidy2000/math/blob/654bd8507f205a930ec3ec32ac93cf9a40c80cfb/research/weil-split-witt-ten-cube-complete-mixed-frontier.md) gives 80 centers with at most 64 marks. At 80 centers each parity shore is an optimal (10,40,4) Best code. By [Litsyn–Vardy's uniqueness theorem](https://research.ibm.com/publications/the-uniqueness-of-the-best-code), normalize the even shore to the [published representative A](https://users.aalto.fi/~pat/opt/40_4.txt). Then:

- There are exactly **10** odd shores B with eight contacts against that fixed A, and they form a single orbit under the 320 isometries fixing A.
- Each has four contacts in each of two named directions and none in the other eight. Up to cube isometry every optimal 80-center board is therefore the same; there are **58,060,800** labelled boards on the fixed coordinate cube, and the full stabilizer has order **64**.
- There is **no** 80-center board with 9 through 15 contacts. The next possible count is 16 (80 choices of B for the fixed A). Thus the next-highest maximum mark capacity at 80 centers is 48. Requiring even 49 marks already selects the optimal orbit.

## Complete census of odd shores for one fixed even shore

A cube isometry writes x↦P x xor t, where P permutes coordinates. For a stabilizer of A, t must be one of its 40 words. For each t, find all permutations sending A to A xor t. The number of weight-four words containing any fixed pair is an invariant of a coordinate permutation. Use these pair counts to prune the permutation recursion, then test the entire word set at each surviving leaf. This computes 320 stabilizers and the identity is the only pure translation.

Let H be the coordinate projections of these stabilizers, so |H|=320. One representative P of each right coset in S₁₀/H, followed by every odd t, gives every distinct odd shore exactly once. To see existence, changing P within its right coset composes the parametrization with a stabilizer of A and merely changes the translation. For uniqueness, two parametrizations of the same B differ by a stabilizer; if they have the same P the pure-translation kernel is trivial. The lexicographic representative test is small: after fixing earlier positions, P(i) must be the least image among the orbit of i under members of H fixing those positions. Recursively impose this inequality on all future entries. This gives 11,340 permutation representatives and 5,806,080 distinct B.

Because cross contacts are a matching, one table of the 400 odd neighbors of A suffices for the contact count at every B word. The nonzero histogram entries, contact count followed by number of odd shores, are:
```
8: 10  16: 80  20: 1,360  22: 4,160  23: 4,480  24: 26,100  25: 21,504  26: 111,360  27: 136,320  28: 412,000  29: 462,080  30: 933,760  31: 824,960  32: 1,196,800  33: 714,240  34: 605,440  35: 189,312  36: 140,240  37: 6,400  38: 14,400  40: 1,074
```

Applying all 320 stabilizers of A to one of the ten eight-contact shores recovers all ten. There are 2⁹·10!/320 possible even shores by parity-preserving orbit-stabilizer, hence ten times that many labelled full boards. Transitivity already holds with parity-preserving isometries. The full cube isometry group has 2¹⁰·10! members, so its stabilizer order is 64.

## Standalone replay

```js
const C=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013];
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const valid=new Uint8Array(1024);for(const x of C)valid[x]=1;
const code=(x,p)=>{let y=0;for(let i=0;i<10;i++)if(x>>i&1)y|=1<<p[i];return y;};
function pairs(t){const T=C.map(x=>x^t).filter(x=>pc(x)===4);return Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>T.reduce((s,x)=>s+(x>>i&x>>j&1),0)));}
const M=pairs(0), sig=M.map(r=>r.slice().sort((a,b)=>a-b).join(","));
const group=[];
for(const t of C){
 const N=pairs(t),ns=N.map(r=>r.slice().sort((a,b)=>a-b).join(",")),p=[];
 function visit(k,mask){if(k===10){if(C.every(x=>valid[code(x,p)^t]))group.push([p.slice(),t]);return;}
 for(let j=0;j<10;j++)if(!(mask>>j&1)&&sig[k]===ns[j]&&p.every((x,i)=>M[k][i]===N[j][x])){
 p.push(j);visit(k+1,mask|(1<<j));p.pop();
 }}
 visit(0,0);
}
const kernel=C.filter(t=>C.every(x=>valid[x^t]));if(group.length!==320||kernel.length!==1)throw Error("Aut");
const use=Array.from({length:10},(_,i)=>[...new Set(group.filter(([p])=>p.slice(0,i).every((x,k)=>x===k)).map(([p])=>p[i]))]);
const nearest=new Uint8Array(1024);for(const a of C)for(let i=0;i<10;i++)nearest[a^(1<<i)]=1;
const odd=Array.from({length:1024},(_,i)=>i).filter(i=>pc(i)%2),hist=new Int32Array(41),opt=[];
let np=0;
function explore(p,used,threshold){
 if(p.length===10){
  np++;const a=C.map(x=>code(x,p));
  for(const t of odd){let c=0;for(const x of a)c+=nearest[x^t];hist[c]++;if(c===8)opt.push([p.slice(),t]);}
  return;
 }
 const i=p.length;
 for(let j=threshold[i]+1;j<10;j++)if(!(used>>j&1)){
  const h=threshold.slice();for(const k of use[i])if(k>i)h[k]=Math.max(h[k],j);
  explore([...p,j],used|(1<<j),h);
 }
}
explore([],0,Array(10).fill(-1));
if(np!==11340||hist.slice(0,8).some(x=>x))throw Error("cosets");

const key=a=>a.slice().sort((x,y)=>x-y).join(",");
const [p0,t0]=opt[0], B0=C.map(x=>code(x,p0)^t0);
const O=new Set(group.map(([p,t])=>key(B0.map(x=>code(x,p)^t))));
if(opt.length!==10||O.size!==10||opt.some(([p,t])=>!O.has(key(C.map(x=>code(x,p)^t)))))throw Error("not one orbit");
for(const [p,t] of opt){
 const d=new Int32Array(10);for(const a of C)for(const b of C){const x=a^code(b,p)^t;if(pc(x)===1)d[Math.log2(x)]++;}
 if(Array.from(d).filter(Boolean).sort((x,y)=>x-y).join(",")!=="4,4")throw Error("named directions");
}
if(hist[8]!==10||hist.slice(9,16).some(Boolean)||hist[16]!==80)throw Error("contact gap");
console.log(np,Array.from(hist));
```

The [eight-cube direction census](https://github.com/eliottcassidy2000/math/blob/ff74a9a2efec486fefbbfede0b449cf64845a73a/research/hardy-split-witt-eight-cube-saturated-contact-orbits.md) separates the abstract matching from physical direction labels; the [one-contact eight-cube result](https://github.com/eliottcassidy2000/math/blob/80fa4646ed767d2b41dc371aee6c567ccd18d982/research/split-witt-eight-cube-one-contact-unique-orbit.md) motivates checking isometry orbits rather than just counting normalized extensions; the [marked doubling switch](https://github.com/eliottcassidy2000/abstract-structures/blob/f6572cecd0c36710e17d11690dd9414868cfd221/abstract-concepts/witt-marked-doubling-independent-coordinate-switches.md) shows why retaining direction labels can improve transfer to physical bit blocks. This classification is for saturated 80-center ten-cube boards, not for arbitrary center counts, a higher cube, or arithmetic gluing.
