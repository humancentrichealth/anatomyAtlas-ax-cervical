# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Independent sign and nearest-triangle controls for the exact source grid."""
import json
import struct
import subprocess

import author as a

g=a.run_path()/'geometry'
field=g/'exact-native-r56.sdf'
raw=field.read_bytes()
magic,n,*axes=struct.unpack_from('<8sI6f',raw)
assert magic==b'Q42SDF16' and n==56
origin,pitch=axes[:3],axes[3:]
survey=json.loads((g/'axial-levels.json').read_bytes())['rows']
controls=[dict(region=f'C{row["level"]} {which}',pointM=data['centroidM'],sign=1)
          for row in survey for which,data in row['apertures'].items()]
for y,z in [(-.018,.012),(-.039,.012),(-.058,.013),(-.079,.013),(-.101,.010),(-.126,.008)]:
    controls.append(dict(region='vertebral-body cortex and medulla',pointM=[0.,y,z],sign=-1))
for axis in range(3):
    for index in (0,n-1):
        cell=[28,28,28]
        cell[axis]=index
        controls.append(dict(region=f'exterior lattice face {axis}:{index}',
            pointM=[v+d*i for v,d,i in zip(origin,pitch,cell)],sign=1))
path=g/'exact-native-r56-control-inputs.json'
path.write_text(json.dumps(controls),encoding='utf-8')
r=subprocess.run(['node',str(a.HERE/'sample-field.cjs'),str(g/'exact-native-face-data.json'),str(field),str(path)],
                 check=True,encoding='utf-8',capture_output=True)
result=json.loads(r.stdout)
result.update(nativeGeometry=a.pin(a.source_primary()),denseField=a.pin(field),
    gridBasis='positive X left, positive Y superior, positive Z anterior, axis-aligned metre chart',
    bandVoxels=4,nominalPaddingM=.003,
    check='Independent positive Z ray parity and exhaustive nearest triangle distance for the 33 native mesh controls.')
a.native.save(g/'exact-native-r56-controls.json',result)
direct=a.whole_folder()/(a.SLUG+'.sdfb')
if direct.exists():
    native_o,native_d,size,_,distance=a.surface.field_lattice(direct)
    assert size==[56,56,56] or size==(56,56,56),size
    rows=[]
    for item in result['samples']:
        idx=item['idx']
        val=distance(tuple(idx))
        p=[o+d*i for o,d,i in zip(native_o,native_d,idx)]
        correspondence=max(abs(x-y) for x,y in zip(p,item['pointM']))
        assert correspondence<.00001 and val*item['exhaustiveSignedM']>0,(item,val)
        rows.append(dict(region=item['region'],latticeIndex=idx,nativeSamplePointM=p,
            signedNativeM=val,signedDiagnosticM=item['exhaustiveSignedM'],coordinatesDifferenceM=correspondence,
            absoluteDistanceDifferenceM=abs(val-item['exhaustiveSignedM'])))
    a.native.save(g/'native-r56-independent-comparison.json',dict(field=a.pin(direct),referenceField=a.pin(field),
        nativeOriginM=native_o,nativeSpacingM=native_d,nativeGridSize=size,rows=rows,
        meaning='All native route, cortical and exterior signs agree with independent exact geometry. Far-field magnitudes may differ through narrow-band brick quantization and pruning.'))
