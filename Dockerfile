FROM debian:trixie

WORKDIR /svmtk

RUN apt-get update && apt-get install -y \
    bzip2 \
    cmake \
    curl \
    g++ \
    libboost-all-dev \
    libeigen3-dev \
    libgmp3-dev \
    libmpfr-dev \
    xz-utils \
    zlib1g-dev \
    git \
    python3-dev \
    python3-numpy \
    python3-pip \
    python3-setuptools

# Downlod CGAL and pybind
RUN mkdir external && cd external && \
    git clone https://github.com/pybind/pybind11.git --branch=v3.1.0 && \
    git clone https://github.com/CGAL/cgal.git --branch=v6.2.1

# ADD demos demos
ADD examples examples
ADD include include
ADD python python
# ADD source source
ADD tests tests
ADD CMakeLists.txt .
ADD setup.py .
ADD pyproject.toml .
ADD README.md .
ADD REQUIREMENTS.md .

RUN python3 -m pip install --break-system-packages --no-build-isolation .
ADD tests tests 

