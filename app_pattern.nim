import std/random
import nimPNG

const
  patternSize* = 32
  layersCount* = 64 #128

type Pixel = tuple[x, y: int]

proc checkPixel(layer: seq[Pixel], pixel: Pixel): bool =
  result = true
  for x in -2..2:
    for y in -2..2:
      var tPixel = (x: pixel.x + x, y: pixel.y + y)
      if tPixel.x < 0: tPixel.x += patternSize
      if tPixel.y < 0: tPixel.y += patternSize
      if tPixel.x > patternSize - 1: tPixel.x -= patternSize
      if tPixel.y > patternSize - 1: tPixel.y -= patternSize
      if layer.contains tPixel:
        return false

proc generatePatterns*(): seq[seq[Pixel]] =
  var pixels: seq[Pixel]

  for x in 0..<patternSize:
    for y in 0..<patternSize:
      pixels.add (x, y)

  for l in 0..<layersCount:
    result.add @[]
    for p in 0..<((patternSize*patternSize) div layersCount):
      let origPixelPos = rand(pixels.low..pixels.high)
      var pixelPos = origPixelPos
      while result[l].high != p:
        block findPixel:
          let pixel = pixels[pixelPos]
          if not result[l].checkPixel(pixel):
            let oldPixelPos = pixelPos
            pixelPos = (pixelPos + 1) mod pixels.len
            if pixelPos == origPixelPos:
              echo "Unable to place pixel in layer ", l
              for ll in countdown(l-1, 0):
                if result[ll].checkPixel(pixel):
                  echo "Can be placed in layer ", ll
                  for i, nPixel in result[ll]:
                    if result[l].checkPixel(nPixel):
                      echo "Stealing pixel ", nPixel
                      result[l].add nPixel
                      result[ll][i] = pixel
                      pixels.del oldPixelPos
                      break findPixel
              quit 1
            break findPixel
          pixels.del pixelPos
          result[l].add pixel

proc generatePatternsPreference*(): seq[seq[Pixel]] =
  var
    pixels: seq[Pixel]
    preferred: seq[Pixel]

  for x in 0..<patternSize:
    for y in 0..<patternSize:
      pixels.add (x, y)
      #if x mod 3 == 0 and y mod 3 == 0:
      #  preferred.add (x, y)

  for l in 0..<layersCount:
    result.add @[]
    for p in 0..<((patternSize*patternSize) div layersCount):
      block preferredBlock:
        if preferred.len == 0: break preferredBlock
        let origPixelPos = rand(preferred.low..preferred.high)
        var pixelPos = origPixelPos
        while result[l].high != p:
          block findPixel:
            let pixel = preferred[pixelPos]
            if not result[l].checkPixel(pixel):
              let oldPixelPos = pixelPos
              pixelPos = (pixelPos + 1) mod preferred.len
              if pixelPos == origPixelPos:
                break preferredBlock
              break findPixel
            pixels.del pixels.find pixel
            preferred.del pixelPos
            result[l].add pixel
      block normalBlock:
        let origPixelPos = rand(pixels.low..pixels.high)
        var pixelPos = origPixelPos
        while result[l].high != p:
          block findPixel:
            let pixel = pixels[pixelPos]
            if not result[l].checkPixel(pixel):
              let oldPixelPos = pixelPos
              pixelPos = (pixelPos + 1) mod pixels.len
              if pixelPos == origPixelPos:
                echo "Unable to place pixel in layer ", l
                for ll in countdown(l-1, 0):
                  if result[ll].checkPixel(pixel):
                    echo "Can be placed in layer ", ll
                    for i, nPixel in result[ll]:
                      if result[l].checkPixel(nPixel):
                        echo "Stealing pixel ", nPixel
                        result[l].add nPixel
                        result[ll][i] = pixel
                        pixels.del oldPixelPos
                        if preferred.contains pixel:
                          preferred.del preferred.find pixel
                        break findPixel
                return result
              break findPixel
            if preferred.contains pixel:
              preferred.del preferred.find pixel
            pixels.del pixelPos
            result[l].add pixel
    #if l == 0:
    #  reset preferred
    for pixel in result[^1]:
      for x in -1..1:
        for y in -1..1:
          #if x != 0 and y != 0: continue
          var nPixel = (pixel.x + x, pixel.y + y)
          if nPixel[0] < 0: nPixel[0] += patternSize
          if nPixel[1] < 0: nPixel[1] += patternSize
          if nPixel in pixels and nPixel notin preferred:
            preferred.add nPixel

when isMainModule:
  let layers = generatePatterns()
  echo layers
  for l, layer in layers:
    var data = newSeq[uint8](patternSize * patternSize)
    echo l, ": ", layer.len
    for pixel in layer:
      data[pixel.x + pixel.y * patternSize] = 255
    echo savePng("layer_" & $l & ".png", data, LCT_GREY, 8, patternSize, patternSize)


