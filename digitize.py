"""Optional extraction from the publisher PDFs, with PyMuPDF. No PDFs distributed."""
import sys
import fitz
import numpy as np


def centres(paths):
    for path in paths:
        x, y, X, Y = path['rect']
        yield (x+X)/2, (y+Y)/2


def extract(prb, reports):
    with fitz.open(prb) as doc:
        paths = doc[3].get_drawings()
        points = list(centres([p for p in paths if p['fill'] and
                              110 < p['rect'].x0 < 200 and 89 < p['rect'].y0 < 186]))
        assert len(points) == 8
        # Trace the printed theoretical line separately from recomputing Eq. 17.
        xy = np.array([tuple(item[-1]) for a in paths[39:41] for item in a['items']])
        trace = np.vstack([[107.895,192.254],xy[::20],xy[-1]])
        trace = (trace-[107.896,192.254])*[.6/154.313,-.02/116.220]
        trace[0] = 0
        np.savetxt('data/printed_line.csv',trace,fmt='%.6f',delimiter=',',
                   header='delta_z,G',comments='')
        data = [(.6*(x-107.896)/154.313, .02*(192.254-y)/116.220) for x,y in points]
        np.savetxt('data/shear.csv', sorted(data), fmt=['%.5f','%.6f'], delimiter=',',
                   header='delta_z,G', comments='')
    with fitz.open(reports) as doc:
        paths = doc[5].get_drawings()
        points = list(centres([p for p in paths if p['type'] in ('f','fs') and len(p['items']) == 4 and
                              all(seg[0]=='c' for seg in p['items']) and
                              443 < p['rect'].x0 < 532 and 58 < p['rect'].y0 < 128]))
        # The uppermost marker has separate fill and stroke paths.
        assert len(points) == 54
        # The red curve is independent of the marker positions.
        red = paths[172]
        assert red['color'] == (1.,0.,0.) and len(red['items']) == 836
        xy = np.unique([tuple(v) for seg in red['items'] for v in seg[1:]],axis=0)
        x, y = (xy[:,0]-441.21)/19.992, (125.25-xy[:,1])/28.
        grid = np.linspace(.05,4.95,99)
        np.savetxt('data/emulsion_line.csv',np.c_[grid,np.interp(grid,x,y)],
                   fmt='%.6f',delimiter=',',header='delta_z,printed_delta_P_kPa',comments='')
        data = [((x-441.21)/19.992, (125.25-y)/28.00) for x,y in points]
        np.savetxt('data/emulsion.csv', sorted(data), fmt='%.4f', delimiter=',',
                   header='delta_z,delta_P_kPa', comments='')


if __name__ == '__main__':
    extract(*sys.argv[1:])
