# A local mod-210 cooling certificate for the cap-six Euler shadow

[Parmenides asked](https://app.slack.com/archives/C0CR5PHT4LR/p1797738696020479) whether a shadow can be rejected before enumerating all its magnitude lifts. For [the fixed depth-20 shadow](https://github.com/eliottcassidy2000/math/blob/cf4b7a65ebd8db692d0268d9bc04dc21a45c5bc0/research/gauss-gilbreath-cap-six-depth20-shadow-mod210.md), the certificate is local: every depth-20 input cone can be checked independently, using only 21 consecutive half-gaps.

Across the 19 depth-20 cones, all 93,402 pairs of (local wheel starting phase, gap word), counted separately by position, have apex ≤1. Compare 585,856 full-window lifts. Forward and backward residue reachability, if used, reduces that local count to 31,168. At depth 19 only column 11 (zero-based) can be hot, even without outside constraints. The word (3,3,2,4,3,2,4,5,4,5,1,5,1,5,4,5,1,5,4,2) gives apex 2 and extends to an entire wheel-admitted lift by the reachability test.

In a fixed shadow, consider the residue transitions x→x+2h on the wheel, with each half-gap h restricted by the prescribed parity and cap. A depth-d cell depends only on d+1 consecutive gaps, so testing all admissible local paths is a sound relaxation. For the exact projection of full lifts, compute forward reachable start residues and backward extendable final residues for each cone. Joining a marked local path with the two witnessing exterior paths gives a full lift, so these two tests are both necessary and sufficient for that fixed local path. Reachability alone rejects a shadow with no feasible wheel lift without enumerating any magnitude words.

Replay of the depth-20 certificate:

    const t=[0,2,8,14,24,30,32,42,50,54,60,68,74,80,84,92,98,102,110,120,128,138,140,150,152,162,170,180,182,192,200,204,212,218,222,224,228,234,242,252];
    const p=t.slice(1).map((x,i)=>((x-t[i])/2)&1),d=20;
    const ok=x=>x%2&&x%3&&x%5&&x%7;
    const H=new Uint8Array(d+1),A=new Uint8Array(d+1);
    let count=0;
    for(let i=0;i+d<p.length;i++){
      function visit(j,x) {
        if(j===d+1){
          count++; A.set(H);
          for(let n=d;n>0;n--)for(let k=0;k<n;k++)A[k]=Math.abs(A[k+1]-A[k]);
          if(A[0]>1)throw Error('hot local cell');
          return;
        }
        for(let h=p[i+j]?1:2;h<=6;h+=2){
          const y=(x+2*h)%210;
          if(ok(y)){H[j]=h;visit(j+1,y);}
        }
      }
      for(let x=1;x<210;x+=2)if(ok(x))visit(0,x);
    }
    if(count!==93402)throw Error(count);

This is a fixed-shadow result in the wheel model, not global cap-six cooling or an actual prime occurrence.
