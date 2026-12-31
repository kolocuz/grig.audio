package grig.audio;

/*
 * util.c
 * Copyright 2009-2019 John Lindgren and Michał Lipski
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

class FFTVisualization
{
    private static final LOG10_20:Float = 20 / Math.log(10);

    private var xscale = new Array<Float>();
    private var _graph = new Array<Int>();

    private static function computeLogXScale(bands:Int):Array<Float> {
        var xscale = new Array<Float>();
        xscale.resize(bands + 1);
        xscale[bands] = Math.pow(256, 1) - 0.5;
        for (i in 0...bands)
            xscale[i] = Math.pow(256, i / bands) - 0.5;
        return xscale;
    }

    private static function computeFreqBand(freq:Array<Float>, xscale:Array<Float>, band:Int, bands:Int):Float {
        var a:Int = Math.ceil(xscale[band]);
        var b:Int = Math.floor(xscale[band + 1]);
        var n:Float = 0.0;

        if (b < a)
            n += freq[b] * (xscale[band + 1] - xscale[band]);
        else {
            if (a > 0)
                n += freq[a - 1] * (a - xscale[band]);
            while (a < b) {
                n += freq[a];
                a++;
            }
            if (b < 256)
                n += freq[b] * (xscale[band + 1] - b);
        }

        // fudge factor to make the graph have the same overall height as a
        // 12-band one no matter how many bands there are
        n *= bands / 12;

        #if python
        if (n < 0)
            return Math.NaN;
        #end

        return Math.log(n) * LOG10_20;
    }

    public function new() {}

    public function makeLogGraph(freq:Array<Float>, bands:Int, dbRange:Int, intRange:Int):Array<Int> {
        // conversion table for the x-axis
        if (xscale.length != bands + 1) {
            xscale = computeLogXScale(bands);
        }

        // Scratch buffer reused across calls: callers must not hold on to the
        // returned array past the next makeLogGraph() call.
        if (_graph.length != bands)
            _graph.resize(bands);
        for (i in 0...bands) {
            var val:Float = computeFreqBand(freq, xscale, i, bands);
            #if python
            if (Math.isNaN(val)) {
                _graph[i] = 0;
                continue;
            }
            #end
            // scale (-db_range, 0.0) to (0.0, int_range)
            val = (1 + val / dbRange) * intRange;
            _graph[i] = FFT.clamp(Std.int(val), 0, intRange);
        }

        return _graph;
    }
}