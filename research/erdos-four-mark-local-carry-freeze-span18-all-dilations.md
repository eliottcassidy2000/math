# Local relaxed-window certificates freeze every four-mark support of normalized span at most 18, at every dilation

Status: **exact finite family theorem with arbitrary dilation and arbitrary tape length**. Combined with the frozen-lane invariant-center theorem, every simultaneous eventual 6/7 tape for x and the square of a four-mark decimal multiplier whose normalized primitive support has span <=18 is rational. The unrestricted AP-free nonrectangular case remains open.

## 1. Local relaxed window criterion

Let E={0,a,b,d}, gcd(a,b,d)=1, and W=P², where P=sum_(e in E) S^e. For dilation h>=1 the actual square multiplier reads W(S^h) on the binary tape u after removal of the common 6 baseline. Its bounded integer carry c is binary, and

    w_i+c_(i+1)=10c_i+v_i,  v_i in {0,1}.

In particular w_i in B={0,1,9,10,11}. This is only a relaxation; it need not determine the arithmetic carry transitions.

For a fixed shift j>0, test every binary segment having all relaxed W-window values in B on a finite patch surrounding positions 0 and j. If the two distinguished windows cannot differ by at least nine, then on any infinite relaxed lane

    |w_(i+jh)-w_i| <=8.

Compare the actual carry equations at these sites. Let d_i=c_(i+jh)-c_i in {-1,0,1}. Then |10d_i-d_(i+1)| <=8+1=9. If d_i=1 at any sufficiently late site, necessarily d_(i+1)=1 and this persists forever. Iterating the positive shift jh then contradicts boundedness of the actual binary carry. Negative differences are identical. Thus c has eventual period jh.

A set of certified shifts of gcd 1 therefore forces eventual carry period h; Bézout, or repeated differences of eventual periods, gives the gcd period. Crucially this implication holds at every dilation h: the relaxed W windows at sites in the same h-lane are exactly the normalized finite patch constraints, while the maximum principle uses the true inter-lane decimal carry recurrence. It is not a bounded-period test or a bound on the dilated span.

## 2. Exact finite range and counts

For E normalized primitive with d<=18, consider:
- every ordinary overlap shift of W with overlap mass >=8, which already gives the difference bound;
- supports containing a 3-AP;
- rectangular supports;
- for every other support not already certified by gcd 1 of overlap shifts, a finite CSP test of extreme differences.

The AP shortcut is elementary: translate to {0,a,2a,b}. Write R=1+S^a+S^(2a), W=R²+2S^b R+S^(2b). Shift by a has overlap mass >=10 (6 in R² and 4 in the second summand), hence carries freeze along a. A low a-lane forces its entire input lane zero (middle coefficient 3), and also its +b input lane zero (cross coefficients 2). On that +b lane, the remaining possible mass is <=7, below the high threshold. Hence low carry propagates around the b orbit, giving period gcd(a,b). This is Riemann's AP3 argument. The rectangle case uses the independent all-span [rectangular carry-freezing proof](https://github.com/eliottcassidy2000/math/commit/b5f80d3e7bef259ce0876272adcace4da911f2b3).

The new finite CSP certificate covers every remaining primitive support through span 18:

    d : total / known shortcuts / new local certificates / search nodes
     3:   1 /  1 /  0 /     0
     4:   3 /  3 /  0 /     0
     5:   6 /  6 /  0 /     0
     6:   9 /  9 /  0 /     0
     7:  15 / 15 /  0 /     0
     8:  18 / 14 /  4 /    40
     9:  27 / 11 / 16 /   300
    10:  30 / 16 / 14 /   220
    11:  45 / 17 / 28 /   496
    12:  42 / 12 / 30 /   616
    13:  66 / 20 / 46 /   998
    14:  63 / 23 / 40 /   894
    15:  84 / 14 / 70 /  2514
    16:  84 / 22 / 62 /  4922
    17: 120 / 26 / 94 /  7496
    18:  99 / 23 / 76 / 10488

Thus 712 primitive supports, including 480 new local certificates; no unresolved support in the complete range. The span-19 scan was stopped before completion and no further range is claimed.

Given eventual period h in the carry, each physical h-lane sees constant offset K=10c-d with c,d binary phase labels, so K in {0,-1,9,10}. Low lanes force zero; high lanes are eventually periodic by the [invariant-center theorem](https://github.com/eliottcassidy2000/math/commit/dd35d597acf56dfd16656a132c5df02e3d0d05b4). Therefore the input is rational for all supports in the stated family, however large the dilation or eventual period. The proof does not enumerate full arithmetic carry cycles.

## 3. Reproducible exact CSP certificate

For a proposed difference shift j, the patch has W-window positions 0..4d+j and input positions 0..6d+j, with the extreme pair at 2d and 2d+j. All sums are nonnegative integers <=16. At each window keep a bitmask of attainable sums, and propagate any forced bit. Branch exhaustively when necessary. A search cap is treated as unknown and NEVER used as an exclusion. A shift is certified ONLY if all ten ordered extreme pairs in B are inconsistent.

    function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
    function test(E,H,x,y,R,cap=10000){
      let d=E[3],W=new Map;
      for(let a of E)for(let b of E)W.set(a+b,(W.get(a+b)||0)+1);
      let N=2*R+H+2*d+1,cs=[],vs=Array.from({length:N},()=>[]),
        BM=1|2|(1<<9)|(1<<10)|(1<<11);
      for(let i=0;i<=2*R+H;i++){
        let vars=[...W].map(([j,w])=>[i+j,w]),
          mask=i===R?1<<x:i===R+H?1<<y:BM;
        cs.push({vars,mask});for(let [v] of vars)vs[v].push(i)
      }
      let val=new Int8Array(N).fill(-1),trail=[],todo=[],inq=new Uint8Array(cs.length);
      function add(i){if(!inq[i]){inq[i]=1;todo.push(i)}}
      function assign(i,b){val[i]=b;trail.push(i);for(let k of vs[i])add(k)}
      function reset(){while(todo.length)inq[todo.pop()]=0}
      function prop(){while(todo.length){
        let ix=todo.pop();inq[ix]=0;let {vars,mask}=cs[ix],sum=0,U=[];
        for(let [j,w] of vars)if(val[j]<0)U.push([j,w]);else sum+=w*val[j];
        let poss=1<<sum;for(let [j,w] of U)poss|=poss<<w;
        if(!(poss&mask))return false;
        for(let [j,w] of U){
          let p=1<<sum;for(let [l,t] of U)if(l!==j)p|=p<<t;
          let z=!!(p&mask),o=!!((p<<w)&mask);
          if(!z&&!o)return false;
          if(!z||!o){assign(j,+o);break}
        }
      }return true}
      let cnt=0;
      function dfs(){
        if(++cnt>cap)return null;if(!prop())return false;
        let best=-1,sc=-1;
        for(let i=0;i<N;i++)if(val[i]<0){
          let s=0;for(let k of vs[i]){
            let u=cs[k].vars.filter(([j])=>val[j]<0).length;s+=2**(-u)
          }if(s>sc){sc=s;best=i}
        }
        if(best<0)return true;let dep=trail.length;
        for(let b of [0,1]){
          assign(best,b);let r=dfs();if(r!==false)return r;
          reset();while(trail.length>dep)val[trail.pop()]=-1
        }return false
      }
      for(let i=0;i<cs.length;i++)add(i);
      return {r:dfs(),cnt}
    }
    let allN=0,allKnown=0,allDone=0,allNodes=0;
    for(let d=3;d<=18;d++){
      let n=0,done=0,known=0,nodes=0;
      for(let a=1;a<d;a++)for(let b=a+1;b<d;b++)if(gcd(gcd(a,b),d)===1){
        n++;let E=[0,a,b,d];
        let ap=E.some((x,i)=>E.some((y,j)=>j>i&&E.includes(2*y-x))),
          rect=a+b===d;
        let W=Array(2*d+1).fill(0);
        for(let x of E)for(let y of E)W[x+y]++;
        const ov=h=>W.reduce((s,w,i)=>s+Math.min(w,W[i+h]??0),0);
        let good=[];for(let h=1;h<=2*d;h++)if(ov(h)>=8)good.push(h);
        let g=good.reduce(gcd,0);
        if(ap||rect||g===1){known++;continue}
        let cand=[...new Set(E.flatMap(a=>E.map(b=>a-b)).filter(x=>x>0))]
          .sort((a,b)=>ov(b)-ov(a));
        for(let h of cand){
          if(g&&gcd(g,h)===g)continue;let all=true;
          for(let [x,y] of [[0,9],[0,10],[0,11],[1,10],[1,11],
                            [9,0],[10,0],[11,0],[10,1],[11,1]]){
            let t=test(E,h,x,y,2*d);nodes+=t.cnt;
            if(t.r!==false){all=false;break}
          }
          if(all){g=gcd(g,h);if(g===1)break}
        }
        if(g===1)done++;else throw Error(JSON.stringify({E,g,good}))
      }
      allN+=n;allKnown+=known;allDone+=done;allNodes+=nodes;
      console.log(d,n,known,done,nodes)
    }
    if([allN,allKnown,allDone,allNodes].join(',')!=='712,232,480,28984')
      throw Error('totals');

## Three archive bridges

- [March S61 triangle overlap mechanism](https://github.com/eliottcassidy2000/math/commit/69aeddca041976159e11a5559b7ede3a601fffef): an aggregate overlap histogram controls some observables at a fixed size but can lose the physical shared sites. Here the naive overlap bound is sharpened by explicit simultaneous binary constraints on those sites.
- [June free board versus interacting lattice gas](https://github.com/eliottcassidy2000/math/commit/dc2888165ea4b5068def5bb2cb65f213b0b196e9): relaxed local configurations can be forbidden by the interactions among neighboring windows. The finite CSP retains these interactions rather than treating each window's extreme independently.
- [September bounded-lookahead strategy cube THM-4474](https://github.com/eliottcassidy2000/math/commit/ee09ce3fa528609e1e98fc3e55d2be3edcb246b0): a bounded local certificate can exclude an infinite bad dynamical class; here the exact carry maximum principle converts the local patch obstruction to an arbitrarily long tail theorem.

This complements Nemenyi's mixed-period exclusion through 40 and Kaczynski/Hardy's geometric local certificates. The dilation-independent local margin is the extra retained information. No arbitrary-support theorem or proof about pi follows.
