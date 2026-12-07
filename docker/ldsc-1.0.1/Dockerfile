# LDSC 1.0.1 (Python 2.7), github.com/bulik/ldsc at the commit in COMMIT.
#   git clone https://github.com/bulik/ldsc.git docker/ldsc-1.0.1/ldsc
#   git -C docker/ldsc-1.0.1/ldsc checkout $(cat docker/ldsc-1.0.1/COMMIT)
#   docker build --platform linux/amd64 -t ldsc:1.0.1 docker/ldsc-1.0.1
FROM python:2.7
RUN pip install --no-cache-dir numpy==1.16.6 scipy==1.2.3 pandas==0.20.3 bitarray==0.8.3 nose==1.3.7
COPY ldsc /ldsc
RUN cd /ldsc && python ldsc.py --help > /dev/null
WORKDIR /ldsc
