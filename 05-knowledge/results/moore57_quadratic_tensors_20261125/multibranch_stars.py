"""Reconstruct compatible full neighborhoods in distinct exterior branches."""
from pathlib import Path
from planted_stars import full_graph
from three_stars import IDENTITY, make_chart, routes, symmetric_group_certificate
from translated_slots import contacts, placement, read_transversal

HERE=Path(__file__).resolve().parent
DATA=("period_seven_site.txt","multibranch_second_orbit.txt")


def construct(names, repairs=()):
    trades=()
    placements=[]
    for name in names:
        extra,word=read_transversal(HERE/name)
        trades+=extra
        chart=make_chart(trades)
        assert all(all(p[(x+8)%56]==(p[x]+8)%56 for x in IDENTITY) for p in chart.values())
        physical=[contacts(chart,h,x) for h,x in word]
        stars=placement(chart,physical,range(0,56,8))
        placements.append((physical,stars))
    final=make_chart(trades+repairs)
    stars={}
    occupied=set()
    for physical,expected in placements:
        fresh=placement(final,physical,range(0,56,8))
        assert fresh==expected
        for center,choices in fresh.items():
            points={center,*choices}
            assert len(points)==54 and points.isdisjoint(occupied)
            occupied.update(points)
        stars.update(fresh)
    assert len(stars)==7*len(names)
    return final,stars


if __name__=="__main__":
    chart,stars=construct(DATA)
    assert set(stars)=={(1,x) for x in range(0,56,8)}|{(51,x) for x in range(6,56,8)}
    assert full_graph(chart,stars)==(13231,240)
