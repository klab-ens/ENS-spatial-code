from pathlib import Path
import base64,cv2 as cv
im=cv.imread('../../../shared/HE_review_v1/GSM9106293_CD1.png')
img=base64.b64encode(cv.imencode('.jpg',im,[cv.IMWRITE_JPEG_QUALITY,97])[1]).decode()
Path('CD1-editor.html').write_text(Path('code/editor.html').read_text().replace('DATAHERE',Path('data.json').read_text()).replace('IMAGEHERE',img))
