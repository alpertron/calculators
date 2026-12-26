/*
 This file is part of Alpertron Calculators.

 Copyright 2025 Dario Alejandro Alpern

 Alpertron Calculators is free software: you can redistribute it and/or modify
 it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or
 (at your option) any later version.

 Alpertron Calculators is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.

 You should have received a copy of the GNU General Public License
 along with Alpertron Calculators.  If not, see <http://www.gnu.org/licenses/>.
*/

    .arch armv8-a
    .global ClassicalMult
    .type ClassicalMult, %function
    .text
    .align 4
/*
 Multiply two groups of nbrLen limbs. The first one starts at idxFactor1
 and the second one at idxFactor2. The 2*nbrLen limb result is stored
 starting at idxFactor1. Use arrayAux as temporary storage.
 Accumulate products by result limb.

 On input:
 w0: Index to arr of multiplicand.
 w1: Index to arr of multiplier.
 w2: Number of limbs.
 Other registers:
 x0: Pointer to multiplicand, then multiplier. Also pointer to product.
 x7: x1 = carry between columns.
 x4: x3 = Sum of products of double limbs in a column during long multiplication.
 x6: x5 = Product of double limbs in a column during long multiplication.
 x8, x9, ... = Double limbs of multiplicand and multiplier.
 */

    MA0 .req x8
    MA1 .req x10
    MA2 .req x12
    MA3 .req x14
    MA4 .req x16
    MA5 .req x19
    MA6 .req x21
    MA7 .req x23
    MB0 .req x9
    MB1 .req x11
    MB2 .req x13
    MB3 .req x15
    MB4 .req x17
    MB5 .req x20
    MB6 .req x22
    MB7 .req x24

    MA0L .req w8
    MA1L .req w10
    MA2L .req w12
    MA3L .req w14
    MA4L .req w16
    MA5L .req w19
    MA6L .req w21
    MA7L .req w23
    MB0L .req w9
    MB1L .req w11
    MB2L .req w13
    MB3L .req w15
    MB4L .req w17
    MB5L .req w20
    MB6L .req w22
    MB7L .req w24

    /* x3:x4 accumulator, x5:x6 temporary regs,
       x1:x7 carry (low:high), x0 output */

    .macro FIRST a, b
    mul   x3, \a, \b
    umulh x4, \a, \b
    .endm

    .macro MAC a, b
    mul   x5, \a, \b
    umulh x6, \a, \b
    adds  x3, x3, x5
    adc   x4, x4, x6
    .endm

    /* Add input carry, saves two 31-bit limbs and sets x1 to low carry */
    .macro CLOSE off, hi=xzr
    adds  x3, x3, x1
    adc   x4, x4, \hi
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #\off]
    extr  x1, x4, x3, #62
    .endm
    
    .macro FINAL_CARRY off
    and   x5, x1, #0x7fffffff
    lsr   x6, x1, #31
    stp   w5, w6, [x0, #\off]
    .endm
    
ClassicalMult:
    /* Get external values and pointers to buffers. */
    adrp x3, :got:arr
    ldr x3, [x3, #:got_lo12:arr] /* x3 = Pointer to arr. */
    add x0, x3, x0, lsl #2       /* x0 = Pointer to multiplier. */
    adr x13, mm_jump_table       /* Jump to specific multiplication routine. */    
    add x13, x13, x12, lsl #2
    br x13
 
ClassicalMult1Limb:
    ldp w5, w6, [x0]             /* w5 = Multiplicand, w6 = Multiplier */
    umull x9, w5, w6             /* Compute product */
    lsr x10, x9, #31             /* Get most significant limb */
    bic w9, w9, #0x80000000      /* Get least significant limb */
    stp w9, w10, [x0]            /* Save product */
    ret

ClassicalMult2Limbs:
    ldp w5, w6, [x0]
    orr x5, x5, x6, lsl #31      /* x5 = Multiplicand */
    ldp w6, w7, [x0, #8]
    orr x6, x6, x7, lsl #31      /* x6 = Multiplier */
    mul x3, x5, x6
    umulh x4, x5, x6             /* x4: x3 = Product */
    and x9, x3, #0x7fffffff      /* Get limb #0 of product */
    ubfx x10, x3, #31, #31       /* Get limb #1 of product */
    stp w9, w10, [x0]            /* Store product in memory */
    extr x9, x5, x4, #62
    and x9, x9, #0x7fffffff      /* Get limb #2 of product */
    lsr x10, x4, #29             /* Get limb #3 of product */
    stp w9, w10, [x0, #8]        /* Store product in memory */
    ret

ClassicalMult3Limbs:
    ldp w5, w6, [x0]
    ldp w7, w8, [x0, #8]        /* w7: w6: w5 = Multiplicand */
    ldp w9, w10, [x0, #16]      /* w10: w9: w8 = Multiplier */
    umull x11, w5, w8
    lsr x12, x11, #31           /* Compute carry */
    bic w11, w11, #0x80000000   /* Get limb #0 of product */
    umaddl x12, w5, w9, x12
    umaddl x12, w6, w8, x12
    lsr x3, x12, #31            /* Compute carry */
    bic w12, w12, #0x80000000   /* Get limb #1 of product */
    stp w11, w12, [x0]          /* Store limbs #0 and #1 of product in memory */
    umaddl x3, w5, w10, x3
    umaddl x3, w6, w9, x3
    umaddl x3, w7, w8, x3
    lsr x4, x3, #31             /* Compute carry */
    bic w3, w3, #0x80000000     /* Get limb #2 of product */
    umaddl x4, w6, w10, x4
    umaddl x4, w7, w9, x4
    lsr x11, x4, #31            /* Compute carry */
    bic w4, w4, #0x80000000     /* Get limb #3 of product */
    stp w3, w4, [x0, #8]        /* Store limbs #2 and #3 of product in memory */
    umaddl x11, w7, w10, x11
    lsr x12, x11, #31           /* Get limb #5 of product */
    bic w11, w11, #0x80000000   /* Get limb #4 of product */
    stp w11, w12, [x0, #16]     /* Store limbs #4 and #5 of product in memory */
    ret
ClassicalMult4Limbs:
    /* Load multiplicand and multiplier into registers */
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MB0L, w3, [x0, #16]
    orr MB0, x10, x3, lsl #31
    ldp MB1L, w3, [x0, #24]
    orr MB1, MB1, x3, lsl #31
Multiply2DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (1 product) ---- */
    FIRST MA1, MB1
    CLOSE 16
    
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 24
EndMultiply2DoubleLimbs:
    ret
ClassicalMult5Limbs:
    /* Load multiplicand and multiplier into registers */
    ldr MA2L, [x0, #16]
    ldp MB0L, w3, [x0, #20]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #28]
    orr MB1, MB1, x3, lsl #31
    ldr MB2L, [x0, #36]
    b 1f
ClassicalMult6Limbs:
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
    ldp MB0L, w3, [x0, #24]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #32]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #40]
    orr MB2, MB2, x3, lsl #31
1:    
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
Multiply3DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products) ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (2 products) ---- */
    FIRST MA2, MB1
    MAC   MA1, MB2
    CLOSE 24

    /* ---- Column #4 (1 product) ---- */
    FIRST MA2, MB2
    CLOSE 32 
    tbnz w2, #0, EndMultiply3DoubleLimbs
  
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 40
EndMultiply3DoubleLimbs:
    ret
ClassicalMult7Limbs:
    /* Load multiplicand and multiplier into registers */
    ldr MA3L, [x0, #24]
    ldp MB0L, w3, [x0, #28]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #36]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #44]
    orr MB2, MB2, x3, lsl #31
    ldr MB3L, [x0, #52]
    b 1f
ClassicalMult8Limbs:
    ldp MA3L, w3, [x0, #24]
    orr MA3, MA3, x3, lsl #31
    ldp MB0L, w3, [x0, #32]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #40]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #48]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #56]
    orr MB3, MB3, x3, lsl #31
1:
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
Multiply4DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products) ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (4 products: the carry still fits in a word) ---- */
    FIRST MA3, MB0
    MAC   MA2, MB1
    MAC   MA1, MB2
    MAC   MA0, MB3
    CLOSE 24

    /* ---- Column #4 (3 products) ---- */
    FIRST MA3, MB1
    MAC   MA2, MB2
    MAC   MA1, MB3
    CLOSE 32
  
    /* ---- Column #5 (2 products) ---- */
    FIRST MA3, MB2
    MAC   MA2, MB3
    CLOSE 40
  
    /* ---- Column #6 (1 product) ---- */
    FIRST MA3, MB3
    CLOSE 48
    tbnz w2, #0, EndMultiply4DoubleLimbs
  
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 56
EndMultiply4DoubleLimbs:
    ret
ClassicalMult9Limbs:
    /* Load multiplicand and multiplier into registers */
    ldr MA4L, [x0, #32]
    ldp MB0L, w3, [x0, #36]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #44]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #52]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #60]
    orr MB3, MB3, x3, lsl #31
    ldr MB4L, [x0, #68]
    b 1f
ClassicalMult10Limbs:
    ldp MA4L, w3, [x0, #32]
    orr MA4, MA4, x3, lsl #31
    ldp MB0L, w3, [x0, #40]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #48]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #56]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #64]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #72]
    orr MB4, MB4, x3, lsl #31
1:
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
    ldp MA3L, w3, [x0, #24]
    orr MA3, MA3, x3, lsl #31
Multiply5DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products) ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (4 products: the carry still fits in a word) ---- */
    FIRST MA3, MB0
    MAC   MA2, MB1
    MAC   MA1, MB2
    MAC   MA0, MB3
    CLOSE 24

    /* ---- Column #4: input carry in 1 word, output carry in 2 words ---- */
    FIRST MA4, MB0
    MAC   MA3, MB1
    MAC   MA2, MB2
    MAC   MA1, MB3
    MAC   MA0, MB4
    CLOSE 32
    lsr   x7, x4, #62

    /* ---- Column #5: input carry in 2 words, output carry in 1 word ---- */
    FIRST MA4, MB1
    MAC   MA3, MB2
    MAC   MA2, MB3
    MAC   MA1, MB4
    CLOSE 40, x7
  
    /* ---- Column #6 (3 products) ---- */
    FIRST MA4, MB2
    MAC   MA3, MB3
    MAC   MA2, MB4
    CLOSE 48
  
    /* ---- Column #7 (2 products) ---- */
    FIRST MA4, MB3
    MAC   MA3, MB4
    CLOSE 56
  
    /* ---- Column #8 (1 product) ---- */
    FIRST MA4, MB4
    CLOSE 64
    tbnz w2, #0, EndMultiply5DoubleLimbs
  
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 64
EndMultiply5DoubleLimbs:
    ret
ClassicalMult11Limbs:
    stp x19, x20, [sp, #-16]!
    /* Load multiplicand and multiplier into registers */
    ldr MA5L, [x0, #40]
    ldp MB0L, w3, [x0, #44]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #52]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #60]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #68]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #76]
    orr MB4, MB4, x3, lsl #31
    ldr MB5L, [x0, #84]
    b 1f
ClassicalMult12Limbs:
    stp x19, x20, [sp, #-16]!
    /* Load multiplicand and multiplier into registers */
    ldp MA5L, w3, [x0, #40]
    orr MA5, MA5, x3, lsl #31
    ldp MB0L, w3, [x0, #48]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #56]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #64]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #72]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #80]
    orr MB4, MB4, x3, lsl #31
    ldp MB5L, w3, [x0, #88]
    orr MB5, MB5, x3, lsl #31
1:
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
    ldp MA3L, w3, [x0, #24]
    orr MA3, MA3, x3, lsl #31
    ldp MA4L, w3, [x0, #32]
    orr MA4, MA4, x3, lsl #31
Multiply6DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products) ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (4 products: the carry still fits in a word) ---- */
    FIRST MA3, MB0
    MAC   MA2, MB1
    MAC   MA1, MB2
    MAC   MA0, MB3
    CLOSE 24

    /* ---- Column #4: input carry in 1 word, output carry in 2 words ---- */
    FIRST MA4, MB0
    MAC   MA3, MB1
    MAC   MA2, MB2
    MAC   MA1, MB3
    MAC   MA0, MB4
    CLOSE 32
    lsr   x7, x4, #62

    /* ---- Column #5 (6 products) ---- */
    FIRST MA5, MB0
    MAC   MA4, MB1
    MAC   MA3, MB2
    MAC   MA2, MB3
    MAC   MA1, MB4
    MAC   MA0, MB5
    CLOSE 40, x7
    lsr   x7, x4, #62

    /* ---- Column #6 (5 products) ---- */
    FIRST MA5, MB1
    MAC   MA4, MB2
    MAC   MA3, MB3
    MAC   MA2, MB4
    MAC   MA1, MB5
    CLOSE 48, x7
    lsr   x7, x4, #62

    /* ---- Column #7: input carry in 2 words, output carry in 1 word ---- */
    FIRST MA5, MB2
    MAC   MA4, MB3
    MAC   MA3, MB4
    MAC   MA2, MB5
    CLOSE 56, x7
  
    /* ---- Column #8 (3 products) ---- */
    FIRST MA5, MB3
    MAC   MA4, MB4
    MAC   MA3, MB5
    CLOSE 64
 
    /* ---- Column #9 (2 products) ---- */
    FIRST MA5, MB4
    MAC   MA4, MB5
    CLOSE 72
  
    /* ---- Column #10 (1 product) ---- */
    FIRST MA5, MB5
    CLOSE 80
    tbnz w2, #0, EndMultiply6DoubleLimbs
  
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 88
    /* ---- Restore registers and go out ---- */
EndMultiply6DoubleLimbs:
    ldp x19, x20, [sp], #16
    ret
ClassicalMult13Limbs:
    stp x19, x20, [sp, #-32]!
    stp x21, x22, [sp, #16]
    /* Load multiplicand and multiplier into registers */
    ldr MA6L, [x0, #48]
    ldp MB0L, w3, [x0, #52]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #60]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #68]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #76]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #84]
    orr MB4, MB4, x3, lsl #31
    ldp MB5L, w3, [x0, #92]
    orr MB5, MB5, x3, lsl #31
    ldr MB6L, [x0, #100]
    b 1f
ClassicalMult14Limbs:
    stp x19, x20, [sp, #-32]!
    stp x21, x22, [sp, #16]
    /* Load multiplicand and multiplier into registers */
    ldp MA6L, w3, [x0, #48]
    orr MA6, MA6, x3, lsl #31
    ldp MB0L, w3, [x0, #56]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #64]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #72]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #80]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #88]
    orr MB4, MB4, x3, lsl #31
    ldp MB5L, w3, [x0, #96]
    orr MB5, MB5, x3, lsl #31
    ldp MB6L, w3, [x0, #104]
    orr MB6, MB6, x3, lsl #31
1:
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
    ldp MA3L, w3, [x0, #24]
    orr MA3, MA3, x3, lsl #31
    ldp MA4L, w3, [x0, #32]
    orr MA4, MA4, x3, lsl #31
    ldp MA5L, w3, [x0, #40]
    orr MA5, MA5, x3, lsl #31
Multiply7DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products) ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (4 products: the carry still fits in a word) ---- */
    FIRST MA3, MB0
    MAC   MA2, MB1
    MAC   MA1, MB2
    MAC   MA0, MB3
    CLOSE 24

    /* ---- Column #4: input carry in 1 word, output carry in 2 words ---- */
    FIRST MA4, MB0
    MAC   MA3, MB1
    MAC   MA2, MB2
    MAC   MA1, MB3
    MAC   MA0, MB4
    CLOSE 32
    lsr   x7, x4, #62

    /* ---- Column #5 (6 products) ---- */
    FIRST MA5, MB0
    MAC   MA4, MB1
    MAC   MA3, MB2
    MAC   MA2, MB3
    MAC   MA1, MB4
    MAC   MA0, MB5
    CLOSE 40, x7
    lsr   x7, x4, #62

    /* ---- Column #6 (7 products)---- */
    FIRST MA6, MB0
    MAC   MA5, MB1
    MAC   MA4, MB2
    MAC   MA3, MB3
    MAC   MA2, MB4
    MAC   MA1, MB5
    MAC   MA0, MB6
    CLOSE 48, x7
    lsr   x7, x4, #62

    /* ---- Column #7 (6 products) ---- */
    FIRST MA6, MB1
    MAC   MA5, MB2
    MAC   MA4, MB3
    MAC   MA3, MB4
    MAC   MA2, MB5
    MAC   MA1, MB6
    CLOSE 56, x7
    lsr   x7, x4, #62

    /* ---- Column #8 (5 products) ---- */
    FIRST MA6, MB2
    MAC   MA5, MB3
    MAC   MA4, MB4
    MAC   MA3, MB5
    MAC   MA2, MB6
    CLOSE 64, x7
    lsr   x7, x4, #62

    /* ---- Column #9: input carry in 2 words, output carry in 1 word ---- */
    FIRST MA6, MB3
    MAC   MA5, MB4
    MAC   MA4, MB5
    MAC   MA3, MB6
    CLOSE 72, x7
  
    /* ---- Column #10 (3 products) ---- */
    FIRST MA6, MB4
    MAC   MA5, MB5
    MAC   MA4, MB6
    CLOSE 80
  
    /* ---- Column #11 (2 products) ---- */
    FIRST MA6, MB5
    MAC   MA5, MB6
    CLOSE 88

    /* ---- Column #12 (1 product) ---- */
    FIRST MA6, MB6
    CLOSE 96
    tbnz w2, #0, EndMultiply7DoubleLimbs
   
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 104
    /* ---- Restore registers and go out ---- */
EndMultiply7DoubleLimbs:
    ldp   x21, x22, [sp, #16]
    ldp   x19, x20, [sp], #32
    ret
ClassicalMult15Limbs:
    stp x19, x20, [sp, #-48]!
    stp x21, x22, [sp, #16]
    stp x23, x24, [sp, #32]
    /* Load multiplicand and multiplier into registers */
    ldr MA7L, [x0, #56]
    ldp MB0L, w3, [x0, #60]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #68]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #76]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #84]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #92]
    orr MB4, MB4, x3, lsl #31
    ldp MB5L, w3, [x0, #100]
    orr MB5, MB5, x3, lsl #31
    ldp MB6L, w3, [x0, #108]
    orr MB6, MB6, x3, lsl #31
    ldr MB7L, [x0, #116]
    b 1f
ClassicalMult16Limbs:
    stp x19, x20, [sp, #-48]!
    stp x21, x22, [sp, #16]
    stp x23, x24, [sp, #32]
    /* Load multiplicand and multiplier into registers */
    ldp MA7L, w3, [x0, #56]
    orr MA7, MA7, x3, lsl #31
    ldp MB0L, w3, [x0, #64]
    orr MB0, MB0, x3, lsl #31
    ldp MB1L, w3, [x0, #72]
    orr MB1, MB1, x3, lsl #31
    ldp MB2L, w3, [x0, #80]
    orr MB2, MB2, x3, lsl #31
    ldp MB3L, w3, [x0, #88]
    orr MB3, MB3, x3, lsl #31
    ldp MB4L, w3, [x0, #96]
    orr MB4, MB4, x3, lsl #31
    ldp MB5L, w3, [x0, #104]
    orr MB5, MB5, x3, lsl #31
    ldp MB6L, w3, [x0, #112]
    orr MB6, MB6, x3, lsl #31
    ldp MB7L, w3, [x0, #120]
    orr MB7, MB7, x3, lsl #31
1:    
    ldp MA0L, w3, [x0, #0]
    orr MA0, MA0, x3, lsl #31
    ldp MA1L, w3, [x0, #8]
    orr MA1, MA1, x3, lsl #31
    ldp MA2L, w3, [x0, #16]
    orr MA2, MA2, x3, lsl #31
    ldp MA3L, w3, [x0, #24]
    orr MA3, MA3, x3, lsl #31
    ldp MA4L, w3, [x0, #32]
    orr MA4, MA4, x3, lsl #31
    ldp MA5L, w3, [x0, #40]
    orr MA5, MA5, x3, lsl #31
    ldp MA6L, w3, [x0, #48]
    orr MA6, MA6, x3, lsl #31
Multiply8DoubleLimbs:
    /* ---- Column #0: no input carry ---- */
    FIRST MA0, MB0
    and   x5, x3, #0x7fffffff
    ubfx  x6, x3, #31, #31
    stp   w5, w6, [x0, #0]
    extr  x1, x4, x3, #62

    /* ---- Column #1 (2 products) ---- */
    FIRST MA1, MB0
    MAC   MA0, MB1
    CLOSE 8

    /* ---- Column #2 (3 products)  ---- */
    FIRST MA2, MB0
    MAC   MA1, MB1
    MAC   MA0, MB2
    CLOSE 16

    /* ---- Column #3 (4 products: the carry still fits in a word) ---- */
    FIRST MA3, MB0
    MAC   MA2, MB1
    MAC   MA1, MB2
    MAC   MA0, MB3
    CLOSE 24

    /* ---- Column #4: input carry in 1 word, output carry in 2 words ---- */
    FIRST MA4, MB0
    MAC   MA3, MB1
    MAC   MA2, MB2
    MAC   MA1, MB3
    MAC   MA0, MB4
    CLOSE 32
    lsr   x7, x4, #62

    /* ---- Column #5 (6 products) ---- */
    FIRST MA5, MB0
    MAC   MA4, MB1
    MAC   MA3, MB2
    MAC   MA2, MB3
    MAC   MA1, MB4
    MAC   MA0, MB5
    CLOSE 40, x7
    lsr   x7, x4, #62

    /* ---- Column #6 (7 products) ---- */
    FIRST MA6, MB0
    MAC   MA5, MB1
    MAC   MA4, MB2
    MAC   MA3, MB3
    MAC   MA2, MB4
    MAC   MA1, MB5
    MAC   MA0, MB6
    CLOSE 48, x7
    lsr   x7, x4, #62

    /* ---- Column #7 (8 products) ---- */
    FIRST MA7, MB0
    MAC   MA6, MB1
    MAC   MA5, MB2
    MAC   MA4, MB3
    MAC   MA3, MB4
    MAC   MA2, MB5
    MAC   MA1, MB6
    MAC   MA0, MB7
    CLOSE 56, x7
    lsr   x7, x4, #62

    /* ---- Column #8 (7 products) ---- */
    FIRST MA7, MB1
    MAC   MA6, MB2
    MAC   MA5, MB3
    MAC   MA4, MB4
    MAC   MA3, MB5
    MAC   MA2, MB6
    MAC   MA1, MB7
    CLOSE 64, x7
    lsr   x7, x4, #62

    /* ---- Column #9 (6 products) ---- */
    FIRST MA7, MB2
    MAC   MA6, MB3
    MAC   MA5, MB4
    MAC   MA4, MB5
    MAC   MA3, MB6
    MAC   MA2, MB7
    CLOSE 72, x7
    lsr   x7, x4, #62

    /* ---- Column #10 (5 products) ---- */
    FIRST MA7, MB3
    MAC   MA6, MB4
    MAC   MA5, MB5
    MAC   MA4, MB6
    MAC   MA3, MB7
    CLOSE 80, x7
    lsr   x7, x4, #62

    /* ---- Column #11: input carry in 2 words, output carry in 1 word ---- */
    FIRST MA7, MB4
    MAC   MA6, MB5
    MAC   MA5, MB6
    MAC   MA4, MB7
    CLOSE 88, x7

    /* ---- Column #12 (3 products) ---- */
    FIRST MA7, MB5
    MAC   MA6, MB6
    MAC   MA5, MB7
    CLOSE 96

    /* ---- Column #13 (2 products) ---- */
    FIRST MA7, MB6
    MAC   MA6, MB7
    CLOSE 104

    /* ---- Column #14 (1 product) ---- */
    FIRST MA7, MB7
    CLOSE 112
    tbnz w2, #0, EndMultiply8DoubleLimbs
    
    /* ---- Final carry (< 2^62): last two limbs ---- */
    FINAL_CARRY 120
    /* ---- Restore registers and go out ---- */
EndMultiply8DoubleLimbs:
    ldp   x23, x24, [sp, #32]
    ldp   x21, x22, [sp, #16]
    ldp   x19, x20, [sp], #48
    ret

mm_jump_table:
    nop
    b ClassicalMult1Limb
    b ClassicalMult2Limbs
    b ClassicalMult3Limbs
    b ClassicalMult4Limbs
    b ClassicalMult5Limbs
    b ClassicalMult6Limbs
    b ClassicalMult7Limbs
    b ClassicalMult8Limbs
    b ClassicalMult9Limbs
    b ClassicalMult10Limbs
    b ClassicalMult11Limbs
    b ClassicalMult12Limbs
    b ClassicalMult13Limbs
    b ClassicalMult14Limbs
    b ClassicalMult15Limbs
    b ClassicalMult16Limbs


    .global AbsSubtractAsm
    .type AbsSubtractAsm, %function
/* ------------------------------------------------------------------ */
AbsSubtractAsm:
    mov   w3, w3                   /* zero-extend nbrLen */
    mov   w14, #0                  /* sign = 0 */
    sub   x6, x3, #1               /* i = nbrLen - 1 */
.Labs_cmp:
    tbnz  x6, #63, .Labs_sub       /* i < 0: all limbs equal */
    ldr   w4, [x0, x6, lsl #2]
    ldr   w5, [x1, x6, lsl #2]
    sub   x6, x6, #1
    cmp   w4, w5
    b.eq  .Labs_cmp
    b.hs  .Labs_sub                /* minuend > subtrahend: no swap */
    mov   w14, #1                  /* sign = 1: exchange the operands */
    mov   x4, x0
    mov   x0, x1
    mov   x1, x4
.Labs_sub:
    add   x7, x3, #1
    lsr   x7, x7, #1               /* pairs of limbs (nbrLen rounded up) */
    lsr   x8, x7, #1               /* groups of two pairs */
    and   x7, x7, #1               /* one pair left over? */
    cmp   x0, x0                   /* C = 1: no borrow */
    cbz   x8, .Labs_tail
.Labs_loop:
    ldp   x4, x9, [x0], #16
    ldp   x5, x10, [x1], #16
    sbcs  x4, x4, x5
    sbcs  x9, x9, x10
    and   x4, x4, #0x7fffffff7fffffff
    and   x9, x9, #0x7fffffff7fffffff
    stp   x4, x9, [x2], #16
    sub   x8, x8, #1               /* does not modify C */
    cbnz  x8, .Labs_loop
.Labs_tail:
    cbz   x7, .Labs_done
    ldr   x4, [x0]
    ldr   x5, [x1]
    sbcs  x4, x4, x5
    and   x4, x4, #0x7fffffff7fffffff
    str   x4, [x2]
.Labs_done:
    mov   w0, w14
    ret
    .size AbsSubtractAsm, .-AbsSubtractAsm

/* ------------------------------------------------------------------ */
/* Register map (h = nbrLen/2, B = base):
   Loop 1: x0 = &B[j], x4 = &B[h+j], x5 = &B[2h+j], x6 = &B[3h+j],
           x7, x8, x9 = raw sums (carry in bit 31), x13 = &B[2h] (end).
   After loop 1: x0 = &B[h], x4 = &B[2h], x5 = &B[3h], x6 = &B[4h].
   w2 = sign and x3 = diff pointer are not touched until the end.        */
    .global ComputeFinalProductAsm
    .type ComputeFinalProductAsm, %function
ComputeFinalProductAsm:
    mov   w1, w1                   /* zero-extend nbrLen */
    add   x4, x0, x1, lsl #1       /* &B[h]   */
    add   x5, x0, x1, lsl #2       /* &B[2h]  */
    add   x6, x5, x1, lsl #1       /* &B[3h]  */
    mov   x13, x5
    mov   x7, #0
    mov   x8, #0
    mov   x9, #0
.Lfp_loop1:
    ldr   w1, [x4]                 /* x = B[h+j]  */
    ldr   w10, [x5]                /* y = B[2h+j] */
    ldr   w14, [x0], #4            /* z = B[j]    */
    ldr   w15, [x6], #4            /* w = B[3h+j] */
    add   w11, w1, w10
    add   w7, w11, w7, lsr #31     /* a1 = x + y + carry1First */
    and   w11, w7, #0x7fffffff     /* t = a1 & MAX */
    add   w12, w14, w11
    add   w8, w12, w8, lsr #31     /* a2 = z + t + carry2Second */
    add   w12, w15, w11
    add   w9, w12, w9, lsr #31     /* a1' = w + t + carry1Second */
    and   w1, w8, #0x7fffffff
    str   w1, [x4], #4             /* B[h+j]  = a2 & MAX */
    and   w10, w9, #0x7fffffff
    str   w10, [x5], #4            /* B[2h+j] = a1' & MAX */
    cmp   x4, x13
    b.ne  .Lfp_loop1

    /* Process carries. */
    mov   x10, x5                  /* &B[3h]: end of the add/subtract loop */
    lsr   w1, w7, #31              /* carry1First */
    lsr   w11, w9, #31             /* carry1Second */
    ldr   w12, [x5]
    add   w11, w11, w1
    add   w11, w11, w12
    and   w12, w11, #0x7fffffff
    str   w12, [x5]
.Lfp_c1:
    lsr   w11, w11, #31
    cbz   w11, .Lfp_c1done
    add   x5, x5, #4
    cmp   x5, x6
    b.hs  .Lfp_c1done
    ldr   w12, [x5]
    add   w11, w11, w12
    and   w12, w11, #0x7fffffff
    str   w12, [x5]
    b     .Lfp_c1
.Lfp_c1done:
    lsr   w11, w8, #31             /* carry2Second */
    ldr   w12, [x4]
    add   w11, w11, w1
    add   w11, w11, w12
    and   w12, w11, #0x7fffffff
    str   w12, [x4]
.Lfp_c2:
    lsr   w11, w11, #31
    cbz   w11, .Lfp_c2done
    add   x4, x4, #4
    cmp   x4, x6
    b.hs  .Lfp_c2done
    ldr   w12, [x4]
    add   w11, w11, w12
    and   w12, w11, #0x7fffffff
    str   w12, [x4]
    b     .Lfp_c2
.Lfp_c2done:

    /* Compute final product: B[h..] +/-= diff. x0 = &B[h], x10 = &B[3h]. */
    sub   x11, x10, x0
    lsr   x11, x11, #3             /* h iterations of two limbs */
    cbz   w2, .Lfp_add
    cmp   x0, x0                   /* C = 1: no borrow */
.Lfp_subloop:
    ldr   x4, [x0]
    ldr   x5, [x3], #8
    sbcs  x4, x4, x5
    and   x4, x4, #0x7fffffff7fffffff
    str   x4, [x0], #8
    sub   x11, x11, #1             /* does not modify C */
    cbnz  x11, .Lfp_subloop
    b.cs  .Lfp_done                /* C = 1: no borrow left */
.Lfp_subprop:
    cmp   x0, x6
    b.hs  .Lfp_done
    ldr   w4, [x0]
    subs  w4, w4, #1               /* C = 0 if the limb was 0: borrow goes on */
    and   w4, w4, #0x7fffffff
    str   w4, [x0], #4
    b.cc  .Lfp_subprop
    b     .Lfp_done
.Lfp_add:
    mov   x9, #0                   /* raw carry (bit 63) */
.Lfp_addloop:
    ldr   x4, [x0]
    ldr   x5, [x3], #8
    add   x4, x4, x5               /* both lanes: sums stay below 2^32 */
    add   x4, x4, x9, lsr #63      /* carry from the previous pair */
    and   x14, x4, #0x80000000
    add   x9, x4, x14, lsl #1      /* carry from the low lane into the high lane */
    and   x15, x9, #0x7fffffff7fffffff
    str   x15, [x0], #8
    sub   x11, x11, #1
    cbnz  x11, .Lfp_addloop
    lsr   x1, x9, #63
    cbz   x1, .Lfp_done
.Lfp_addprop:
    cmp   x0, x6
    b.hs  .Lfp_done
    ldr   w4, [x0]
    add   w4, w4, w1
    and   w14, w4, #0x7fffffff
    str   w14, [x0], #4
    lsr   w1, w4, #31
    cbnz  w1, .Lfp_addprop
.Lfp_done:
    ret
    .size ComputeFinalProductAsm, .-ComputeFinalProductAsm
