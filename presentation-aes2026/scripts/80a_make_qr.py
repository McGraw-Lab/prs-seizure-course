"""QR code for the last content slide of the AES deck.
Usage: python 80a_make_qr.py <URL> The URL should be a redirect the presenter controls (so its destination can be changed after the slides are final); it is printed on the slide under the code. Output: /path/to/scratch/slides_v2/qr_preprint.png and qr_preprint_url.txt"""
import sys; sys.path.insert(0, "/path/to/scratch/pylib"); import qrcode
url = sys.argv[1].strip(); assert url.startswith("http"), "give a full URL starting with http"
q = qrcode.QRCode(error_correction=qrcode.constants.ERROR_CORRECT_H, box_size=16, border=4); q.add_data(url); q.make(fit=True)
q.make_image(fill_color="#14214B", back_color="white").save("/path/to/scratch/slides_v2/qr_preprint.png"); open("/path/to/scratch/slides_v2/qr_preprint_url.txt", "w").write(url); print("QR written for", url)
