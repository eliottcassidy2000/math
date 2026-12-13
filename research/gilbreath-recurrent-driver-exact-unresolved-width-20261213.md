# Full recurrence of heights can leave half the uncertainty intact

Start from the [marked K4 driver reset and fold atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/22c55070688aa2c77425d32a63f38f18090c35ad). The cap-three result is about coalescence at a particular phase. Here is an exact arbitrary-cap obstruction and the matching optimal forced reset in the same one-column driver model.

Take X_(t+1)=|X_t−y_t|, with X_0 allowed anywhere in [0,M]∩Z and driver y_t in [0,M]∩Z. The set of possible X_t remains an interval of integers [L,L+w]. For an interior driver y it folds to [0,max(y−L,L+w−y)], strictly shrinking w; for y outside or at an endpoint it moves isometrically. Thus w can stabilize above one; width at most one is precisely when parity identifies the current state (the two starting parity classes remain opposite at every time).

**Sharp recurring-alphabet bound.** If every driver height recurs infinitely often, the stabilized width is at most floor((M+1)/2), and every integer width from 1 through that bound is attained by an eventually periodic full-alphabet driver. To see the upper bound, for the width w to survive a driver y, some interval of width w must lie wholly to its left or right, i.e. y≥w or y≤M−w. If w>floor((M+1)/2), the middle alphabet includes a y failing both, which must recur. For the construction, first move from width M to w, always keeping L=0: from width D choose the next width D'=max(w,ceil(D/2)) by setting y=D−D'. At [0,w], a driver y≥w sends the lower endpoint to z=y−w, and applying y again returns to [0,w]. For y<w, take the three-step word (w+y,y,w): the lower endpoints are y,0,0. The construction is allowed since y≤M−w. Concatenate one such loop for each y in the full alphabet and repeat. All drivers occur in the loop; not a single step shrinks the interval. At cap 7 the construction retains five heights, three of one parity, indefinitely.

**Optimal designed reset.** An arbitrary driver can halve the width at best, rounding up, each step. The midpoint drive attains each halving. It takes ceil(log2 M) steps to reduce the full range to a width-one interval (M≥1), and no fewer. This is exact even with the pair of starting parity classes tracked separately: every iterate preserves opposite parities between those two classes. A finite occurrence of this input word anywhere forces the reset since every possible current profile is a subset of [0,M]. Recurrence of letters is therefore categorically weaker than recurrence of a particular block.

This compares legitimate integer folds, not independent assignment of parity flags. What it doesn't prove is that the driver words seen in actual consecutive-prime differences are arbitrary or that the required reset word occurs there. It isolates a genuinely joint-word condition to test.

## Replay
343,400 tests of the forbidden-middle characterization and 2,550 explicit periodic witnesses at caps through 100.

```js
function step(L,w,y){return [y<L?L-y:y>L+w?y-L-w:0, Math.max(Math.abs(L-y),Math.abs(L+w-y))-(y<L?L-y:y>L+w?y-L-w:0)];}
function witness(M,w){
 const d=M-w,A=[];let D=M;
 while(D>w){const next=Math.max(w,Math.ceil(D/2));A.push(D-next);D=next;}
 const P=[];
 for(let y=0;y<=M;y++){
  if(y>=w){const z=y-w;P.push(y,w+z);}
  else {if(y>d)throw Error("gap");P.push(w+y,y,w);}
 }
 return [A,P];
}
let comparisons=0,witnesses=0;
for(let M=1;M<=100;M++)for(let w=1;w<=M;w++){
 for(let y=0;y<=M;y++){
 const can=Array.from({length:M-w+1},(_,L)=>step(L,w,y)[1]===w).some(Boolean);
 if(can!==(y<=M-w||y>=w))throw Error("gap test");comparisons++;
 }
 if(w>Math.floor((M+1)/2))continue;
 const [A,P]=witness(M,w);let L=0,D=M;
 for(const y of A)[L,D]=step(L,D,y);
 if(L!==0||D!==w||new Set(P).size!==M+1)throw Error("prefix");
 for(const y of P){[L,D]=step(L,D,y);if(D!==w)throw Error("width");}
 if(L!==0)throw Error("period");witnesses++;
}
console.log({comparisons,witnesses});

```
