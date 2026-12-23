# Hamming (7,4) on the Fano plane: running instructions

## Files

- `hamming.py`: all of the mathematics (polynomial arithmetic over F2, encoding, syndrome decoding, the Fano plane layout, cyclic shifts, and the picture simulation).
- `index.html`: the webpage. It contains a copy of `hamming.py` and runs it in the browser with Brython, a Python interpreter written in JavaScript. The page's JavaScript only draws and passes clicks to the Python function `api`.
- `index.template.html` and `build.py`: to rebuild `index.html` after editing `hamming.py`, run `python3 build.py`.

## Option 1: use the hosted page

Open [the app](https://eggloise.github.io/fano-hamming/) in any modern browser, including on a phone or tablet.

## Option 2: open the webpage on your own computer

Download `index.html` and open it in a browser. It needs an internet connection to load Brython.

## Option 3: run only the Python, in a terminal

```
python3 hamming.py
```

This prints a check that g(x) = 1 + x + x^3 divides x^7 + 1, the number of codewords and the minimum distance, the lines of the Fano plane, the worked round (message 1010, flip bit 4), the two-flip example (flip bits 0 and 1), and a cyclic shift. Only the Python standard library is used.

## Using the app

1. **Sender.** Click the four message bits. The page shows m(x), the codeword c(x) = m(x) g(x), and the seven bits on the Fano plane (blue = 1).
   "Rotate the codeword" moves every bit one place to the right, wrapping bit 6 to bit 0, and confirms that the result is still a codeword.
2. **Channel.** Click points on the plane to flip bits (red outline), or press "Secret random flip" to have the channel flip one bit without showing you which.
3. **Receiver.** Predict the correction: click the point you think the decoder will flip, or choose "No change". Check "Show each dot's 3-digit label" below the plane (or use "How do I figure it out?" / "Do the adding for me") to compute the syndrome by hand.
4. **Decoder.** The decoder uses only the received word. It shows the label sum (the syndrome), the bit it flips, the corrected codeword, and the message recovered by dividing by g(x). With two flips, the line through the two flipped points is drawn in red. Its third point is the bit the decoder wrongly flips.

Presets: "Example: one flipped bit" is the worked round from the assignment (1010, flip bit 4). "Example: two flipped bits" is the example from the figure (flip bits 0 and 1, decoder flips bit 3).

Other sections:

- **Decode any received word.** Type seven bits and see every decoding step.
- **Picture game.** (1) The sender picks a picture (heart, sailboat, cat) or draws one; each row of 8 pixels is sent as two 4-pixel blocks, each encoded as a 7-bit codeword. (2) The spoiler flips bits in the 16 transmitted codewords by tapping them, or adds random noise. (3) The receiver predicts which 4-pixel strips will come out wrong by tapping them on the picture. (4) Each block is decoded from the received word alone; the page says who won (the receiver wins only if the picture is exactly right), checks the prediction, and outlines wrong pixels. Tapping any strip opens a block inspector: sent pixels, encoded 7 bits, received bits, syndrome and the decoder's flip, corrected word, and decoded pixels (fixed, fooled, or untouched).
- **Noisy channel experiment.** The current picture is sent through a channel that flips each bit with probability p (slider), once unprotected and once Hamming coded. "Run it 200 times" compares the two methods over many trials.
- **Behind the scenes: the whole code at a glance.** A collapsible section with all 16 codewords, the minimum distance, the labels v_i = x^i mod g, and the seven lines, all computed by `hamming.py`.
