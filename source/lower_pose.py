# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay C4 pitch through the same C7-rooted hierarchy as the candidate SKL2."""
import math

import author as a


def pitch():
    n=a.native
    base=a.source_primary()
    before,triangles=n.decode_geometry(base)
    counts=[len(n.decode_geometry(p)[0]) for p in a.SOURCES]
    assert sum(counts)==len(before)
    boundary=sum(counts[:4])
    pivot_y,pivot_z=[.001*d for d in (-68.5,8.)]
    radians=math.radians(1)
    c,s=math.cos(radians),math.sin(radians)
    after=[(x,pivot_y+c*(y-pivot_y)-s*(z-pivot_z),pivot_z+s*(y-pivot_y)+c*(z-pivot_z))
           for x,y,z in before[:boundary]]+before[boundary:]
    folder=a.run_path()/'motion'
    path=folder/'cervical-c4-pitch-one-degree.obj'
    if not path.exists():
        with path.open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(a.NOTICE+'\n')
            for p in after:
                stream.write('v '+' '.join(map(str,p))+'\n')
            for tri in triangles:
                stream.write('f '+' '.join(str(i+1) for i in tri)+'\n')
    a.convert(path,folder/'pitch-native','registered-c4-pitch-one-degree')
    leaf=folder/'pitch-native/cervical-c4-pitch-one-degree-archetype.10d'
    restored=n.decode_geometry(leaf)
    assert restored[1]==triangles
    screen=n.intersection_screen(restored)
    assert not screen['properNonAdjacentCrossings'],screen
    unactuated=max(math.dist(x,y) for x,y in zip(before[boundary:],restored[0][boundary:]))
    cranial=max(math.dist(x,y) for x,y in zip(before[:boundary],restored[0][:boundary]))
    assert unactuated<.000006 and cranial>.001
    n.save(folder/'subaxial-pitch-execution.json',dict(rest=a.pin(base),nativeAlternate=a.pin(leaf),
        joint=a.LEVELS[3],directAncestor=a.LEVELS[4],propagatedTo=a.LEVELS[:3],pivotM=[0,pivot_y,pivot_z],
        motorAxis=[1,0,0],angleDegrees=1,stationaryDistanceMm=1000*unactuated,
        maxMovedPointDistanceMm=1000*cranial,crossingScreen=screen,
        scope='One-degree rigid model challenge for the C4 actuator and its superior descendants. Ligaments, discs, facets and physiological range limits are outside this fixture.'))


if __name__=='__main__':
    pitch()
