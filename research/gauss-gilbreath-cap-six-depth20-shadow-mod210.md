# The cap-five extremal Euler shadow still cools at cap six on the mod-210 wheel

Take the ordered parity shadow of [Littlewood's depth-20 template](https://github.com/eliottcassidy2000/math/blob/d008968373ce81a4d590fafae3d7205c0af7b893/research/littlewood-gilbreath-cap-five-prime-euler-sharp-cooling-wheel.md). It is the shadow used in [Weil's span-preserving cap-six hot/cold pair](https://github.com/eliottcassidy2000/math/blob/a5c9ddebc382da7432b8657965bdaac9d902108d/research/weil-gilbreath-cap-six-fixed-span-wheel-admissible-euler-pair.md). Repairing that pair at cap six by changing the integer gaps but keeping the same shadow cannot produce a never-cooling tape on the modest wheel 210.

Precisely: allow each odd half-gap to be 1,3,5 and each even half-gap 2,4,6, and require each listed integer to be coprime to 210. All 585,856 pairs of start phase and gap word cool by half-gap depth 20; 14,336 take exactly 20. The same result holds for the reversed shadow by reflection. The result is at unbounded height but **for this one fixed shadow**, not for all Euler windows at cap six. It applies to genuine prime blocks with this shadow whose sites exceed 7, but does not assert any particular admissible pattern is realized by primes.

| last wheel prime | phase-word pairs | depth exactly 20 |
| --- | ---: | ---: |
| 7 | 585856 | 14336 |
| 11 | 26496 | 2080 |
| 13 | 10112 | 1120 |
| 17 | 2640 | 304 |
| 19 | 1536 | 256 |

The last entry in the last column follows from the exact simple replay below; an additional coprimality *admissibility* check at 23,29,31,37 leaves 1430 phase-word pairs, 194 at depth 20. The latter check allows a fresh start class at each additional prime, not coverage at the particular representative.

## Replay

    const t=[0,2,8,14,24,30,32,42,50,54,60,68,74,80,84,92,98,102,110,120,128,138,140,150,152,162,170,180,182,192,200,204,212,218,222,224,228,234,242,252];
    const p=t.slice(1).map((x,i)=>((x-t[i])/2)&1);
    for (const upper of [7,11,13,17,19]) {
      const primes=[3,5,7,11,13,17,19].filter(q=>q<=upper);
      const W=primes.reduce((x,q)=>x*q,2);
      const allowed=new Uint8Array(W), row=new Uint8Array(39), gaps=new Uint8Array(39);
      for(let x=1;x<W;x+=2) if(primes.every(q=>x%q)) allowed[x]=1;
      const hist=Array(39).fill(0);
      let total=0;
      function dfs(i,x) {
        if(i===39) {
          total++; row.set(gaps);
          for(let n=39;n>=1;n--){
            let binary=true;
            for(let j=0;j<n;j++) if(row[j]>1){binary=false;break;}
            if(binary){hist[39-n]++;return;}
            for(let j=0;j<n-1;j++) row[j]=Math.abs(row[j+1]-row[j]);
          }
          throw Error('hot tape');
        }
        for(let h=p[i]?1:2;h<=6;h+=2){
          const y=(x+2*h)%W;
          if(allowed[y]){gaps[i]=h;dfs(i+1,y);}
        }
      }
      for(let x=1;x<W;x+=2)if(allowed[x])dfs(0,x);
      console.log(upper,total,hist[20],Math.max(...hist.map((v,j)=>v?j:-1)));
    }

Each branch checks the next residue before continuing, so this is an exhaustive wheel proof, not a search bounded in prime height. It gives one concrete boundary for attempts to turn a mod-3 synthetic hot tape into a locally admissible prime template.
