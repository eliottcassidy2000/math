# A zero corridor supports period doubling among multiple Gilbreath fronts

[Weil's two-front law](./weil-gilbreath-opposite-lane-fronts-binary-corridor-and-reflected-remainder.md) gives one fixed front and one eventually fixed reflected remainder. Adding more fronts does not simply iterate that static remainder: a finite train of eight named fronts can have **least period 32** in its moving coordinates. Every such train has an eventual period that is a power of two.

A zero prefix of length 2R allows R double steps, tracking the window's left endpoint two positions to the left on each step. The zero prefix outside the moving window remains zero, since each updated entry uses just three old cells. Writing x_i for the i-th front and x_0=x_(−1)=0, the exact update is
```
x_i' = ||x_i−x_(i−1)|−|x_(i−1)−x_(i−2)|| .
```
This gives an autonomous process on named fronts, physically realizable for any finite horizon by extending the zero corridor. Its values all stay in [0,M] for M the initial maximum, by the local endpoint bound x_i'≤|x_i−x_(i−2)|.

## Period theorem

Once the first i−1 coordinates have reached a common period p, sample coordinate i at that phase every p double steps. Its return map is a composition of maps x↦||x−a|−b| with integer a,b determined by the preceding two coordinates. Each is 1-Lipschitz on the line, and the integer orbit stays within [0,M]. After at most M iterates of that return map the trajectory enters a cycle. The return map is an isometry on that cycle: applying it around one full cycle cannot strictly decrease the distance of any two cyclic states. An isometry of a finite subset of the line is the identity or a reflection, so the new coordinate has period dividing 2p.

The first coordinate is constant; the second reaches a fixed point by Weil's reflected-remainder rule. Therefore for k≥2 the eventual joint period divides 2^(k−2). An entry-time bound is the second-coordinate entry time plus M(2^(k−2)−1), by summing the possible return times stage by stage.

## Explicit nonlinear witnesses

The replay gives least periods 2,4,8,16,32 for the five named trains below; the last two are successive prefixes of the same train. It also checks the last one against ordinary difference rows with a zero corridor, not merely the reduced update.

In contrast, when the entire train lies in {0,M}, the update is XOR across distance two after division by M. At width eight the binary system has period dividing 4, since the nilpotent shift by two to the fourth power vanishes on the train. Thus the period-32 witness uses the integer folds, not just their parity shadow. The example is synthetic and says nothing about prime realization or the leading wall.

```js
function profile(a){
 function next(x){return x.map((z,i)=>Math.abs(Math.abs(z-(x[i-1]??0))-Math.abs((x[i-1]??0)-(x[i-2]??0))));}
 let x=a.slice(),seen=new Map(),t=0;
 while(!seen.has(x.join(","))){seen.set(x.join(","),t++);x=next(x);}
 return [t-seen.get(x.join(",")),seen.get(x.join(",")),x];
}

const samples=[[[11,13,12],2],[[27,24,18,18,8],4],[[41,15,26,13,6,3],8],[[43,11,28,11,9,9,7],16],[[43,11,28,11,9,9,7,3],32]];
for(const [a,p] of samples)if(profile(a)[0]!==p)throw Error(a);
const seed=samples.at(-1)[0],R=34;
let A=Array(2*R).fill(0).concat(seed),x=seed.slice();
for(let t=0;t<=R;t++){
 if(String(A.slice(2*(R-t),2*(R-t)+8))!==String(x))throw Error("moving addresses");
 for(let j=0;j<2;j++)A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));
 x=x.map((z,i)=>Math.abs(Math.abs(z-(x[i-1]??0))-Math.abs((x[i-1]??0)-(x[i-2]??0))));
}
```
