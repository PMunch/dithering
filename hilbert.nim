import bitops
import vmath

const
  startPos = vec2(0, 0)
  fromCorner = vec2(-1, -1)
  toCorner = vec2(1, -1)

proc hilbertSize(iteration: int): float =
  if iteration == 0:
    1.0
  else:
    2.0 * hilbertSize(iteration - 1)

proc drawHilbert(
  pos: Vec2,
  fromCorner: Vec2,
  toCorner: Vec2,
  iteration: int,
  dist: var int,
  pixelCallback: proc(x, y, dist: int)
) =
  if iteration == 0:
    #ctx.addPixel(pos, dist.toColor)
    pixelCallback(pos.x.int, pos.y.int, dist)
    dist += 1
  else:
    var pos = pos
    let
      size = hilbertSize(iteration - 1)
      dir1 = (-toCorner - fromCorner) / 2.0
      dir2 = (toCorner - fromCorner) / 2.0
      dir3 = (fromCorner + toCorner) / 2.0

    drawHilbert(pos, fromCorner, -toCorner, iteration - 1, dist, pixelCallback)
    pos += dir1 * size

    drawHilbert(pos, fromCorner, toCorner, iteration - 1, dist, pixelCallback)
    pos += dir2 * size

    drawHilbert(pos, fromCorner, toCorner, iteration - 1, dist, pixelCallback)
    pos += dir2 * (size - 1) + dir3

    drawHilbert(pos, -fromCorner, toCorner, iteration - 1, dist, pixelCallback)

proc traverseHilbert*(w, h: int, pixelCallback: proc(x, y, dist: int)) =
  let
    dim = max(nextPowerOfTwo(w), nextPowerOfTwo(h))
    iteration = (dim shr 1).firstSetBit

  var dist: int
  drawHilbert(startPos, fromCorner, toCorner, iteration, dist, pixelCallback)

when isMainModule:
  traverseHilbert(15, 31, proc (x, y, dist: int) =
    if x < 360 and y < 320:
      echo x, ", ", y
    else:
      echo x, "x ", y
  )
