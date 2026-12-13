# A prime-cofactor gap above the first mixed seven-orbit pair

This strengthens the [archived one-module cutoff](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/a000568_hidden_symmetry_20261115/TARGETS.md). For a prime p≥11 with p≤765625, any rotational witness of H=7p has only one moved seven-orbit (hence a module).

Three or more moved orbits force H≥175³=5,359,375 by the archived orbit product. Equality would give p=765625, not prime. If there are exactly two moved orbits, the seam must be mixed, since otherwise the two independent rotations would force 49|H. The pair's union U has at least 4,698,337 paths by the archived calculation.

A fixed vertex distinguishing the two blocks sees each uniformly and with opposite signs. Extending the mixed seam census by both orientations of this new vertex gives minimum 20,417,859 by the same exact path recurrence. Thus no outside vertex can distinguish the two blocks below our threshold, by induced monotonicity, and U is a module.

If the quotient after contracting U is nontransitive, it has at least 3 paths (odd parity and a 3-cycle as induced subtournament). Each of these paths can lift through U uninterrupted in H(U) ways. This alone exceeds the threshold. If the quotient is transitive, every Hamilton path visits U uninterrupted, because the other quotient vertices are singleton and in total order, so H(T)=H(U). This rules out hiding a second run via fixed padding.

The exact cofactors from the 288 mixed pairs below 175³/7, and one nontrivial divisor each, are:
    
    671191:211  672407:359  674135:5  675771:3
    676399:233  677069:139  679023:3  679247:41

Replay, with internal skew masks encoded as choosing one element from each pair ±1, ±2, ±3. The first orbit is reduced by simultaneous scaling to interval or Paley; independent origins reduce the seam to a binary necklace. All reductions preserve the two distinguishing signs.

```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Int32Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const small=new Set();let D=Infinity, tables=0;
for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s)){
 tables++;
 const h=H(A[a],A[b],s,0);
 if(h<175**3)small.add(h/7);
 for(const mark of [1,2]) D=Math.min(D,H(A[a],A[b],s,mark));
}
const R=[...small].sort((a,b)=>a-b);
const divisors=[211,359,5,3,233,139,3,41];
if(tables!==288||D!==20417859||R.join()!=='671191,672407,674135,675771,676399,677069,679023,679247'||R.some((p,i)=>p%divisors[i]))throw Error('certificate');
```
