"""Intersect interval Newton enclosures using certified point forces and slopes."""
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path


def read(path):
    return json.loads(Path(path).read_text())


def interval(value):
    return Q(value['lower']), Q(value['upper'])


def contract(bracket, points, boxes, name, index):
    left,right = bracket
    local = [b for b in boxes if b['low'] < right and b['high'] > left]
    slopes = [interval(b[name]) for b in local]
    low_slope = min(a for a,_ in slopes)
    high_slope = max(b for _,b in slopes)
    for x, force in points:
        if bracket[0] <= x <= bracket[1]:
            # By the mean-value theorem beta_zero = x - F(x)/F'(xi).
            candidates = [x-y/m for y in interval(force[index])
                          for m in (low_slope,high_slope)]
            left = max(left,min(candidates))
            right = min(right,max(candidates))
    assert left < right
    return left,right


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('derivatives')
    parser.add_argument('forces',nargs='+')
    args=parser.parse_args()
    boxes=read(args.derivatives)['boxes']
    assert [(v['low'],v['high']) for v in boxes]==[(i,i+1) for i in range(10,100)]
    points=[]
    brackets={name:(Q(10),Q(100)) for name in ('center','four')}
    for box in boxes:
        for name in brackets:
            lower,upper=interval(box[name])
            assert 0 < lower <= upper
    for path in args.forces:
        data=read(path)
        assert data['parameters']['D0_and_D1']=='3'
        pts=data['reported_point_witnesses']
        for x,v in pts.items():
            assert list(map(Q,v['beta']))==[Q(x)]*2
            points.append((Q(x),v['force']))
        for name,index,radius in [('center',0,'0'),('four',1,'4')]:
            spec=data['brackets'][radius]
            left,right=map(Q,spec['beta'])
            assert interval(pts[str(left)]['force'][index])[1]<0
            assert interval(pts[str(right)]['force'][index])[0]>0
            a,b=brackets[name]
            brackets[name]=max(a,left),min(b,right)
    result={}
    for index,(name,pair) in enumerate(brackets.items()):
        lo,hi=contract(pair,points,boxes,name,index)
        # Round out to integer thousandths, using exact rational arithmetic.
        result[name]=[int((lo*1000)//1),int(-((-hi*1000)//1))]
    assert result['center'][1] < result['four'][0]
    print(json.dumps(dict(unit='0.001 in common beta',root_bounds=result),indent=2))


if __name__=='__main__':
    main()
