# Rule30 near-full deficit three: 71 of 72 infinite selector-extension classes excluded

Continue [the inherited four-candidate ladder](https://github.com/eliottcassidy2000/math/blob/ce797964a8c53cbc27e26191d150e0665e90b3b8/research/euclid-rule30-deficit-three-inherited-selector-four-candidate-ladder.md) and [Hadamard's quaternary two-register clock](https://github.com/eliottcassidy2000/math/blob/ae3a47283d007090073fbbd137864fecc6159edd/research/hadamard-rule30-near-full-defect-selectors-quaternary-two-register-clock.md).

**New all-depth obstruction.** In the actual-terminal four-selector extension tree, all but ONE of the 72 combinations (four inherited families × three wrong low digits × six depth residues) have a collision certificate at the very first raw-input transition, for every depth ≥12 in that residue class. All wrong extensions at depth11 are also ruled out directly using the corresponding witness at k=11. Therefore the first possible departure from the four-family ladder is restricted to **family C, newly prepended low digit 0, at k≡4 mod 6 with k≥16**. This is an exact infinite reduction, not an all-depth classification: the exceptional class is unresolved and the four normal extensions are not proved realized at all depths.

## Physical inverse code

Orient base-four digits low-to-high. The four family seed high pairs (after the common low digits) are

    A: (1,1),(3,2),(3,3), repeated d=0
    B: (0,1),(0,2),(0,3), repeated d=0
    C: (0,1),(0,2),(0,3), repeated d=1
    D: (1,0),(1,2),(1,3), repeated d=1.

A wrong extension at depth k has lower guesses p followed by k−3 repeats of d, then one of the high pairs. Here p≠d.

For a lower emitted prefix P, the initializer of a new guessed digit a starts with its two bits (low,high), then processes P via G_y(s)=((y XOR [s≠0])<<1)|(s>>1), recording the emitted high bit after each input. This produces a new prefix F_a(P) and a final initialized digit. The actual external first input y is scanned separately through the initialized digits in order, emitting its next-layer input at each step. Note that T_1(s)=T_0(s) XOR the constant with high bit set at every digit: by induction the input at every successive layer flips, so the output high bit flips and low bit is unchanged. Thus a collision under raw bit0 is simultaneously a collision under raw bit1. If two physical guesses of opposite proposed accept/reject colors collide, no continuation can separate them.

## Pumping certificate

Compare target lower digits to alternative lower guesses specified by a finite prefix u, then a periodic word v of length one or two, and a changed high pair. At a finite base depth k0, check equal post-transition lower states and equal post-transition high pair. Also require the alternative is outside the three selected physical terminal tuples.

The six-layer pump is exact: in BOTH lower initializers, find a slot z such that after the next six low guesses the emitted prefix is exactly its old prefix with twelve zeros inserted at z. Verify that, at the corresponding slot z+2j in each intermediate layer, the initializer's current G_0 state is 0. Inserting twelve zeros therefore preserves terminal state and emits twelve zeros at the corresponding next-layer position. Consequently the same six layers can be repeated indefinitely: after t repeats, the old prefix has 12t zeros inserted at z. The already emitted post-transition lower digits remain unchanged, and the new six post-transition digits repeat because the next-layer input bit returns to its original value. Both alternatives have the same six newly emitted post-transition digits.

For the two high guesses, track the inserted word through each initializer. If feeding the inserted word returns the state at the slot to itself, the terminal initialized digit is unchanged; its newly emitted word is then inserted into the next layer. This proves the high post-transition pair is unchanged under every pump, even when the inserted output contains ones rather than zeros. All checks are finite; no finite-depth extrapolation is used. The current collision equality hence holds for all k=k0+6t.

## Complete finite certificate table

Each row is `[k0,family,p,alternativePrefix,alternativePeriod,alternativeHigh,targetHigh,alternativeSlot,targetSlot]`, with family 0..3 denoting A..D. The only missing combination is (16,2,0). Depth11 is covered by evaluating rows with k0=17 six layers shorter (all twelve checks pass). The preceding classification through depth10 was independently published.

```js
const certs=[[12,0,1,"1","30","10","11",9,2],[12,0,2,"2","0","10","11",2,2],[12,0,3,"2","1","00","11",2,2],[12,1,1,"1","0","00","01",0,0],[12,1,2,"3","1","10","01",1,0],[12,1,3,"2","1","10","01",1,0],[12,2,0,"0","1","32","01",3,2],[12,2,2,"2","1","11","01",1,2],[12,2,3,"2","0","10","01",2,2],[12,3,0,"0","1","11","10",1,1],[12,3,2,"2","3","20","10",2,1],[12,3,3,"2","0","01","10",0,1],[13,0,1,"1","0","00","11",0,2],[13,0,2,"3","1","00","11",2,2],[13,0,3,"2","1","00","11",2,2],[13,1,1,"1","2","10","01",3,0],[13,1,2,"3","1","10","01",1,0],[13,1,3,"2","1","10","01",1,0],[13,2,0,"03","2","10","01",3,2],[13,2,2,"3","0","10","01",2,2],[13,2,3,"2","0","10","01",2,2],[13,3,0,"0","3","20","10",2,1],[13,3,2,"2","1","11","10",1,1],[13,3,3,"2","0","01","10",0,1],[14,0,1,"1","0","10","11",2,2],[14,0,2,"2","0","21","11",1,2],[14,0,3,"2","1","00","11",2,2],[14,1,1,"1","0","00","01",0,0],[14,1,2,"3","1","10","01",1,0],[14,1,3,"2","1","10","01",1,0],[14,2,0,"0","1","00","01",2,2],[14,2,2,"2","1","00","01",2,2],[14,2,3,"2","0","10","01",2,2],[14,3,0,"0","1","11","10",1,1],[14,3,2,"2","3","20","10",2,1],[14,3,3,"2","0","01","10",0,1],[15,0,1,"12","1","10","11",1,2],[15,0,2,"2","0","10","11",2,2],[15,0,3,"2","1","00","11",2,2],[15,1,1,"1","2","10","01",3,0],[15,1,2,"3","1","10","01",1,0],[15,1,3,"2","1","10","01",1,0],[15,2,0,"0","1","11","01",1,2],[15,2,2,"2","1","32","01",3,2],[15,2,3,"2","0","10","01",2,2],[15,3,0,"0","3","20","10",2,1],[15,3,2,"2","1","11","10",1,1],[15,3,3,"2","0","01","10",0,1],[16,0,1,"1","0","21","11",1,2],[16,0,2,"3","1","00","11",2,2],[16,0,3,"2","1","00","11",2,2],[16,1,1,"1","0","00","01",0,0],[16,1,2,"3","1","10","01",1,0],[16,1,3,"2","1","10","01",1,0],[16,2,2,"3","0","10","01",2,2],[16,2,3,"2","0","10","01",2,2],[16,3,0,"0","1","11","10",1,1],[16,3,2,"2","3","20","10",2,1],[16,3,3,"2","0","01","10",0,1],[17,0,1,"1","0","00","11",0,2],[17,0,2,"2","0","21","11",1,2],[17,0,3,"2","1","00","11",2,2],[17,1,1,"1","2","10","01",3,0],[17,1,2,"3","1","10","01",1,0],[17,1,3,"2","1","10","01",1,0],[17,2,0,"0","1","00","01",2,2],[17,2,2,"2","1","00","01",2,2],[17,2,3,"2","0","10","01",2,2],[17,3,0,"0","3","20","10",2,1],[17,3,2,"2","1","11","10",1,1],[17,3,3,"2","0","01","10",0,1]];
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
const high=[["11","32","33"],["01","02","03"],["01","02","03"],["10","12","13"]];
const digits=s=>[...s].map(Number);
const eq=(a,b)=>String(a)===String(b);
function ck(x){if(!x)throw Error("certificate")}
function layer(P,a){let s=a,out=[a&1,a>>1];for(let y of P){s=G(y,s);out.push(s>>1)}return {P:out,s}}
function lower(arr){let P=[],post=[],b=0;for(let a of arr){let r=layer(P,a);P=r.P;let c=G(b,r.s);post.push(c);b=c>>1}return {P,post,b}}
function top(L,h){let P=L.P,b=L.b,O=[];for(let z of digits(h)){let r=layer(P,z);P=r.P;let t=G(b,r.s);O.push(t);b=t>>1}return O}
function pump(L,es,z){let P=L.P.slice(),b=L.b,bs=[],slot=z;
 for(let e of es){let a=e;for(let i=0;i<slot;i++)a=G(P[i],a);ck(a===0);let r=layer(P,e);P=r.P;let v=G(b,r.s);bs.push(v);b=v>>1;slot+=2}
 ck(b===L.b);ck(eq(P,[...L.P.slice(0,z),...Array(12).fill(0),...L.P.slice(z)]));return bs}
function highPump(L,z,h){let P=L.P.slice(),slot=z,U=Array(12).fill(0);for(let hi of digits(h)){let a=hi;for(let i=0;i<slot;i++)a=G(P[i],a);let s=a,outs=[];for(let y of U){s=G(y,s);outs.push(s>>1)}ck(s===a);P=layer(P,hi).P;slot+=2;U=outs}}
function construct(k,i,p,u,v,h,t){let d=i>=2?1:0,L=k-2,pre=digits(u),per=digits(v);
 let target=[p,...Array(L-1).fill(d)],alt=[...pre,...Array.from({length:L-pre.length},(_,j)=>per[j%per.length])];
 ck(!eq(target,alt)||!high[i].includes(h));ck(high[i].includes(t));
 let A=lower(alt),T=lower(target);ck(eq(A.post,T.post)&&eq(top(A,h),top(T,t)));
 return {A,T,es:Array.from({length:6},(_,j)=>per[(j+L-pre.length)%per.length]),d}}
let keys=new Set;
for(let [k,i,p,u,v,h,t,z,w] of certs){
 let {A,T,es,d}=construct(k,i,p,u,v,h,t);ck(!keys.has([k,i,p].join()));keys.add([k,i,p].join());
 ck(eq(pump(A,es,z),pump(T,Array(6).fill(d),w)));highPump(A,z,h);highPump(T,w,t);
 if(k===17)construct(11,i,p,u,v,h,t);
}
ck(keys.size===71);
for(let k=12;k<=17;k++)for(let i=0;i<4;i++)for(let p=0;p<4;p++)if(p!==(i>=2?1:0))ck(keys.has([k,i,p].join())===(k!==16||i!==2||p!==0));
```

The checks were also independently sampled at each certified base plus 6,12,30 further layers, with no failures. Earlier-depth k6 is not extrapolated backward (one certificate there does not apply). The exceptional C/p0 mode remained unclosed in a separate longer-period search; no cap exhaustion is claimed. The priority is a distinct proof of that mode or its first surviving word, not another unmarked row census. None of these inverse-wall results prove the Rule30 center-column prizes.

## Three revived mechanisms
- [S129 actual PRIMEGAME period-six families](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session129_primegame_tournament_partition_20261031/README.md) require priority guards, not just formal products. The six-layer pump similarly explicitly checks the internal slot state before extending the external collision.
- [S132 pure-blue six-term recurrence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session132_fractran_tournament_recursion_20261031/README.md) distinguishes true all-order microstep semantics from a short output prefix. Here the exact insertion loop supplies that missing semantics.
- [S135 priority-aware word acceleration](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session135_fractran_tm_structure_20261101/README.md) preserves actual guarded steps and not merely terminal values; the pumped words preserve emitted prefix and named guesses before using the collision.
