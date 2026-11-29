"""Two genuine accelerated 3x−1 steps realize both one-arc sides of the 1755 fork."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'chanpak_1755_schoenfeld_torsion_20261129'))
from fork_modules import cube
from fork_packings import packing_counts

P=107
FRAMES=((0,1,11,37,30,86,12,15,48,29,33),
        (0,1,10,11,14,100,49,50,4,64,56),
        (0,1,10,86,14,100,49,28,4,64,56))
SHIFTS=(23,11,9)


def advance(x):
    y=3*x-1
    k=(y & -y).bit_length()-1
    return y>>k,k


def lift(r, exponents):
    # 3^t*x = 2^K*x_t + correction. Force x_t odd to fix all valuations.
    correction, K=0,0
    for k in exponents:
        correction=3*correction+(1<<K)
        K+=k
    modulus=1<<(K+1)
    binary=((correction+(1<<K))*pow(3**len(exponents),-1,modulus))%modulus
    return binary+modulus*((r-binary)*pow(modulus,-1,P)%P)


def main():
    frames=[tuple((x+s)%P for x in row) for s,row in zip(SHIFTS,FRAMES)]
    log={pow(2,k,P):k for k in range(1,P)}
    assert len(log)==P-1
    walks=[]
    for col in zip(*frames):
        k=[log[(3*x-1)*pow(y,-1,P)%P] for x,y in zip(col,col[1:])]
        x=lift(col[0],k)
        walk=[x]
        for t,expected in enumerate(k):
            x,val=advance(x)
            assert val==expected and x%P==col[t+1]
            walk.append(x)
        walks.append(walk)
    print('initial positive odd integers:',*[w[0] for w in walks])
    old=None
    for corner,frame in zip((2,0,4),zip(*walks)):
        rows=tuple(sum(1<<j for j,y in enumerate(frame) if pow((y-x)%P,(P-1)//2,P)==1)
                   for x in frame)
        b=list(cube())[corner]
        want=tuple(r | (0 if 238&(1<<i) else 1<<10) for i,r in enumerate(b))+(238,)
        assert rows==want
        _,s,_=packing_counts(rows)
        changed=[] if old is None else [(i,j) for i in range(11) for j in range(i+1,11)
                                         if (rows[i]^old[i])&(1<<j)]
        print('corner',corner,'height',sum((1<<j)*v for j,v in enumerate(s)),'flips',changed)
        old=rows

    print('width orbits mod 10 under 3a−1:',[[((3**k)*x-(3**k-1)//2)%10 for k in range(period)]
                                               for x,period in [(0,4),(1,4),(3,2)]])


if __name__=='__main__':
    main()
