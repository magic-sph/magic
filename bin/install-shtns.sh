#!/bin/bash

ver="" #"3.7" # If you want a specific version

if test ! -d $HOME/local; then
    mkdir $HOME/local
fi

git clone https://gricad-gitlab.univ-grenoble-alpes.fr/schaeffn/shtns.git

cd shtns

if [[ -n $ver ]]; then
    git checkout v$ver
fi

opts="--prefix=$HOME/local"

# Check if a specific compiler is set and select correct flags
if [[ -n $CC ]]; then
    opts="$opts --enable-kernel-compiler=$CC"
fi

if [[ -n $MKLROOT ]]
then
   echo "MKL found, installing with MKL"
   opts="$opts --enable-mkl"
else
   echo "MKL not found, will try to install with FFTW"
fi

is_intel=false
if [[ -n $CC ]] && "$CC" --version 2>/dev/null | grep -qi 'intel'; then
   is_intel=true
   # configure puts -L$prefix/lib into CFLAGS, which icx flags as unused on -c compiles
   export CFLAGS="$CFLAGS -Wno-unused-command-line-argument"
fi

function build_and_install {
   ./configure $opts || exit 1
   if $is_intel; then
      sed -i -e 's/ -complex-limited-range//g' -e 's/ -fcx-limited-range//g' Makefile
      sed -i -e 's/fopenmp/qopenmp/g' Makefile
   fi
   make clean
   make -j
   make install -j
}

# Compile without OpenMP
build_and_install

# Compile with OpenMP
opts="$opts --enable-openmp"
build_and_install