package grig.audio;

/*
 * fft.c
 * Copyright 2011 John Lindgren
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions, and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions, and the following disclaimer in the documentation
 *    provided with the distribution.
 *
 * This software is provided "as is" and without any warranty, express or
 * implied. In no event shall the authors be liable for any damages arising from
 * the use of this software.
 */

// Original c code copyright 2011 John Lindgren, ported to haxe by Thomas J. Webb 2024

class FFT
{
    private static final TWO_PI:Float = 6.2831853;

    private var hamming = new Array<Float>();   // hamming window, scaled to sum to 1
    private var reversed = new Array<Int>();    // bit-reversal table
    private var _rootRe = new Array<Float>();   // real parts of N-th roots of unity
    private var _rootIm = new Array<Float>();   // imaginary parts of N-th roots of unity
    private var n:Int;
    private var logN:Int;

    // Scratch buffers reused on every calcFreq() call: real/imaginary pairs instead of
    // Boxed Complex objects, so a 60 fps analyzer stops allocating n structs per frame.
    private var _real = new Array<Float>();
    private var _imag = new Array<Float>();
    private var _freq = new Array<Float>();

    public function new(n:Int = 512) {
        if (n < 2 || (n & (n - 1)) != 0) {
            throw "FFT size must be a power of two";
        }
        hamming.resize(n);
        reversed.resize(n);
        _rootRe.resize(Std.int(n / 2));
        _rootIm.resize(Std.int(n / 2));

        this.n = n;
        logN = Std.int(log(2.0, n));
        generateTables();

        _real.resize(n);
        _imag.resize(n);
        _freq.resize(Std.int(n / 2));
    }

    // This should be moved to a utility class somewhere
    public static function log(base:Float, x:Float):Float {
        return Math.log(x) / Math.log(base);
    }

    @:generic
    public static function clamp<T:Float>(value:T, lower:T, upper:T):T {
        return value < lower ? lower : (value > upper ? upper : value);
    }

    // Reverse the order of the lowest LOGN bits in an integer.
    private function bitReverse(x:Int):Int {
        var y:Int = 0;

        var i:Int = logN;
        while (i > 0) {
            y = (y << 1) | (x & 1);
            x >>= 1;
            i--;
        }

        return y;
    }

    // Generate lookup tables.
    private function generateTables() {
        for (i in 0...n)
            hamming[i] = 0.54 - 0.46 * Math.cos(i * TWO_PI / (n - 1));
        for (i in 0...reversed.length)
            reversed[i] = bitReverse(i);
        for (i in 0...Std.int(n / 2)) {
            var angle = i * (TWO_PI / n);
            _rootRe[i] = Math.cos(angle);
            _rootIm[i] = Math.sin(angle);
        }
    }

    /* 
     * Perform the DFT using the Cooley-Tukey algorithm.  At each step s, where
     * s=1..log N (base 2), there are N/(2^s) groups of intertwined butterfly
     * operations.  Each group contains (2^s)/2 butterflies, and each butterfly has
     * a span of (2^s)/2.  The twiddle factors are nth roots of unity where n = 2^s.
     */
    private function doFFT() {
        var half:Int = 1;                   // (2^s)/2
        var inv = Std.int(n / 2);           // N/(2^s)

        // loop through steps
        while (inv > 0) {
            // loop through groups
            var g:Int = 0;
            while (g < n) {
                // loop through butterflies
                var b:Int = 0;
                var r:Int = 0;
                while (b < half) {
                    var er = _real[g + b];
                    var ei = _imag[g + b];

                    // odd = roots[r] * a[g + half + b], flat tables avoid object dereferences
                    var wr = _rootRe[r];
                    var wi = _rootIm[r];
                    var xr = _real[g + half + b];
                    var xi = _imag[g + half + b];
                    var oddR = wr * xr - wi * xi;
                    var oddI = wr * xi + wi * xr;

                    _real[g + b] = er + oddR;
                    _imag[g + b] = ei + oddI;
                    _real[g + half + b] = er - oddR;
                    _imag[g + half + b] = ei - oddI;
                    b++;
                    r += inv;
                }
                g += half << 1;
            }

            half <<= 1;
            inv >>= 1;
        }
    }

    // Input is N=512 PCM samples.
    // Output is intensity of frequencies from 1 to N/2=256.
    public function calcFreq(data:Array<Float>):Array<Float> {
        // input is filtered by a Hamming window
        // input values are in bit-reversed order
        for (i in 0...n) {
            var j = reversed[i];
            var sample = i < data.length ? data[i] : 0.0;
            _real[j] = sample * hamming[i];
            _imag[j] = 0.0;
        }

        doFFT();

        // output values are divided by N
        // frequencies from 1 to N/2-1 are doubled
        var halfN = Std.int(n / 2);
        for (i in 0...halfN) {
            var re = _real[1 + i];
            var im = _imag[1 + i];
            _freq[i] = 2 * Math.sqrt(re * re + im * im) / n;
        }

        // frequency N/2 is not doubled
        var reLast = _real[halfN];
        var imLast = _imag[halfN];
        _freq[halfN - 1] = Math.sqrt(reLast * reLast + imLast * imLast) / n;

        return _freq;
    }
}