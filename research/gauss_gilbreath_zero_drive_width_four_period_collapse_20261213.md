# Zero-driven width four has no integer period eight

[Hardy's neutral-run compression](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0) bounds period doubling column by column. [Ramanujan's paired-fold cue](https://app.slack.com/archives/C0CR5PHT4LR/p1797201442289429) points to the exact obstruction. Work with ordered columns x_1,...,x_r from the right boundary inward, updated synchronously by x'_j=|x_j−x_(j−1)| with x_0=0. All heights are nonnegative integers. We prove that at width four every eventual period divides 4, and 4 occurs. The argument uses the integer comparison branches and does not assume a binary strip.

## Width four: a shared folded interval

The first column is constant a. The second eventually lies in [0,a] and reflects there, attaining alternating values u,v with u<=v and u+v=a. If a=0 drop the leading zero column and use the general width-three period bound. Otherwise choose the phase in which the third column sees u and then v. The two-step map on its height x is F_v(F_u(x)), where F_b(x)=|x-b|. It equals
```
v-u+x on [0,u],
a-x   on [u,a],
x-a   on [a,infinity).
```
A genuine two-cycle must be entirely in [u,v]. Indeed an x>a decreases by a until it is at most a, and no input <=a exits that range. For x<u and v>u, there is strict translation until reaching [u,v]; when u=v this branch is fixed. A point in (v,a] maps into [0,u), so cannot lie on a two-cycle. The interval [u,v] is invariant under reflection. If the third-column time trace has period at most 2, the general single-fold isometry lemma gives period at most 4 for the fourth.

In the remaining case that trace is the four-cycle
```
A, A-u, C, C-u,   with A+C=a and A,C>=u .
```
Both paired folds are maps G_b=F_(b-u) F_b with b>=u. On [0,u] they are the same reflection s↦u−s. On s>=u each satisfies G_b(s)<=s−u: split at s=b and s=2b−u to see this directly. For u>0 each pair decreases any height still above u by at least u, until entering [0,u], which is preserved; there the two pair reflections compose to identity. If u=0 each pair is nonincreasing in the sense G_b(s)<=s, so the block map cannot have a nontrivial cycle either. This forbids the final doubling in both cases. The initial state (1,0,0,0) reaches period 4 (indeed the binary orbit is already periodic).

Consequently for every width r>=4 the crude dyadic period bound improves from 2^(r−1) to 2^(r−2) by Hardy's doubling lemma on appended columns. The proof does not claim the latter is optimal for r>4. For width four this exact period may be combined with any preperiod estimate to certify a neutral-run replacement length.

## Exact zero-run compression at cap two at every width

If all initial entries are 0 or 2, the update is exactly twice the binary zero-boundary Pascal map; there is no transient. Otherwise let j be the first position of a 1. All preceding entries remain in {0,2}; position j stays forever 1, because its right input is 0 or 2. The [single-1 cap front](https://github.com/eliottcassidy2000/abstract-structures/commit/40bb888fd62369cfde8b48ff91172050f8d1104d) now makes every column farther left binary by time r-j. The two decoupled blocks after that time have Pascal periods: before j the scaled binary block has period dividing the next power of two at least j-1; after j the constant-one driver gives period dividing the next power of two at least r-j+1 (adjoin the constant boundary coordinate). Thus the full eventual period divides the next power P of two at least r. This is sharp: initial (2,0,...,0) is a scaled binary Pascal orbit of least period P.

The largest transient is r−1, attained by initial (1,2,0,...,0) for r>=2. The 2 advances by one slot per tick into as yet untouched zero slots, and cannot ever return after the constant-1 front. Hence the *uniform* longest needed replacement time for a pure zero run is exactly (r−1)+(P−1). The lower bound combines the largest transient and period because eventual periodicity is for the simultaneous operator on all states, not just one trajectory. For cap 2, width 4 this gives 6 instead of the generic 21.

## Replay

The following checks every width-four state through cap 12; binomial-scale period and cap-two preperiod are also tested at widths through 8. It measures actual integer orbits, not a prime boundary assumption.

```js
function check(H,r,per,trans=Infinity){
 const b=H+1,N=b**r,next=new Uint32Array(N),P=new Uint32Array(N),T=new Int32Array(N).fill(-1);
 let mx=0,mp=0;
 for(let z=0;z<N;z++){
  let z0=z,y=0,c=0,w=1;
  for(let j=0;j<r;j++){let v=z0%b;z0=(z0-v)/b;y+=w*Math.abs(v-c);c=v;w*=b;}
  next[z]=y;
 }
 for(let z=0;z<N;z++){
  if(T[z]>=0)continue;
  const a=[],idx=new Map();let x=z;
  while(T[x]<0&&!idx.has(x)){idx.set(x,a.length);a.push(x);x=next[x];}
  if(T[x]<0){
   const i=idx.get(x),p=a.length-i;
   for(let j=i;j<a.length;j++){P[a[j]]=p;T[a[j]]=0;}
   a.length=i;
  }
  while(a.length){const w=a.pop();T[w]=T[next[w]]+1;P[w]=P[next[w]];}
  if(per%P[z]||T[z]>trans)throw Error([H,r,z,P[z],T[z]]);
  mx=Math.max(mx,T[z]);mp=Math.max(mp,P[z]);
 }
 return [mx,mp];
}
for(let h=1;h<=12;h++)if(check(h,4,4)[1]!==4)throw Error("period");
for(let r=1;r<=8;r++){
 let p=1;while(p<r)p*=2;
 if(check(2,r,p,r-1).join()!==[r-1,p].join())throw Error("sharpness");
}
```
