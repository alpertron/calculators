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

    .syntax unified
    .arch armv7-a
    .thumb
    .global ClassicalMult
    .thumb_func
    .type ClassicalMult, %function
    .text
    .align 4
/*
 Multiply two groups of nbrLen limbs. The first one starts at idxFactor1
 and the second one at idxFactor2. The 2*nbrLen limb result is stored
 starting at idxFactor1. Use arrayAux as temporary storage.
 Accumulate products by result limb.

 On input:
 r0: Index to arr of multiplicand.
 r1: Index to arr of multiplier.
 r2: Number of limbs.
 Other registers used in the code:
 r3: Pointer to arr.
 r4: Pointer to arrAux.

                                 A  B | C  D | E  F
                                 H  I | J  K | L  M
                                 ======+======+=====
                                AM BM |CM DM |EM FM
                            AL |BL CL |DL EL |FL
                         ------+------+-----
                         AK BK |CK DK |EK FK
                     AJ |BJ CJ |DJ EJ |FJ
                  ------+------+------
                  AI BI |CI DI |EI FI
              AH |BH CH |DH EH |FH

  Before the outer loop, the first two lines are computed in groups of two limbs.
  The outer loop processes two lines at a time, in groups of two limbs.
  */
  
    .macro START_MULT_EVEN_LIMBS
    ldr r6, [r1], #4            /* Get multiplicand limbs #0 and #1 and incr ptr */
    ldr r7, [r1], #4            /* r6=M, r7=L */
    ldr r8, [r0]                /* Get multiplier limbs #0 and #1 (r8=F, r9=E) */
    ldr r9, [r0, #4]
    umull r10, r14, r8, r6      /* Compute product F*M */
    bic r12, r10, #0x80000000
    str r12, [r4]               /* Store limb #0 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r9, r6      /* Add product of limbs of both factors (E*M) */
    umlal r10, r14, r8, r7      /* Add product of limbs of both factors (F*L) */
    bic r12, r10, #0x80000000
    str r12, [r4, #4]           /* Store limb #1 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    .endm

    .macro MULT_FIRST_TWO_LINES, offset
    umlal r10, r14, r9, r7      /* Add product of limbs of E*L */
    ldr r8, [r0, #\offset]      /* Get limb of multiplier (r8=D) */
    ldr r9, [r0, #4+\offset]    /* Get limb of multiplier (r9=C) */
    umlal r10, r14, r8, r6      /* Add product of limbs of D*M */
    bic r12, r10, #0x80000000
    str r12, [r4, #\offset]     /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r9, r6      /* Add product of limbs of C*M */
    umlal r10, r14, r8, r7      /* Add product of limbs of D*L */
    bic r12, r10, #0x80000000
    str r12, [r4, #4+\offset]   /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    .endm

    .macro END_MULT_FIRST_TWO_LINES, offset
    umlal r10, r14, r9, r7      /* Add product of limbs of A*L */
    bic r12, r10, #0x80000000
    str r12, [r4, #\offset]
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    str r10, [r4, #4+\offset]
    .endm

    /* dw=1: load product limbs 0,1 with ldrd (r3 is 8-byte aligned, even path).
       dw=0: two ldr (odd path: r3 is 4 mod 8). */
    .macro START_MULT_OTHER_LINES_P, dw=1
    ldrd  r6, r7, [r1], #8      /* r6 = K, r7 = J, incr ptr */
    ldrd  r8, r9, [r0]          /* r8 = F, r9 = E */
    .if \dw
    ldrd  r10, r12, [r3]        /* r10 = product limb 0, r12 = product limb 1 */
    .else
    ldr   r10, [r3]
    ldr   r12, [r3, #4]
    .endif
    mov   r14, #0
    umlal r10, r14, r8, r6      /* F*K + product limb 0 */
    bic   r11, r10, #0x80000000
    str   r11, [r3]             /* Store limb 0 */
    lsl   r11, r14, #1          /* carry = (r14:r10) >> 31 */
    lsr   r14, r14, #31
    orr   r10, r11, r10, lsr #31
    ldr   r11, [r3, #8]         /* Preload product limb 2 for MULT_OTHER_LINES_P */
    adds  r10, r10, r12         /* + product limb 1 */
    adc   r14, r14, #0
    umlal r10, r14, r9, r6      /* E*K */
    umlal r10, r14, r8, r7      /* F*J */
    ldrd  r8, r5, [r0, #8]      /* Preload D, C for MULT_OTHER_LINES_P */
    bic   r12, r10, #0x80000000
    str   r12, [r3, #4]         /* Store limb 1 */
    lsl   r12, r14, #1
    lsr   r14, r14, #31
    orr   r10, r12, r10, lsr #31
    ldr   r12, [r3, #12]        /* Preload product limb 3 */
    .endm

    /* off: offset (bytes) of this pair in multiplier and in product.
       ra : register holding E (previous high multiplier limb).
       rb : register holding C (high limb of this pair).
       preload: 0 = nothing (even path, last pair)
                1 = another MULT_OTHER_LINES_P follows: load D', C', and
                    product limbs 0', 1' into r8, ra, r11, r12
                2 = odd path, last pair: load A into r8 and the product
                    limb into r11, for END_MULT_OTHER_LINES_ODD_LIMBS_P */
    .macro MULT_OTHER_LINES_P, off, ra, rb, preload
    umlal r10, r14, \ra, r7     /* E*J */
    umlal r10, r14, r8, r6      /* D*K */
    adds  r10, r10, r11         /* + product limb 0 */
    adc   r14, r14, #0
    .if \preload
    ldr   r11, [r3, #\off+8]    /* Next pair: product limb 0 (r11 is free) */
    .endif
    bic   \ra, r10, #0x80000000 /* ra (E) is dead: use it as temporary */
    str   \ra, [r3, #\off]      /* Store limb */
    lsl   \ra, r14, #1          /* carry = (r14:r10) >> 31 */
    lsr   r14, r14, #31
    orr   r10, \ra, r10, lsr #31
    adds  r10, r10, r12         /* + product limb 1 */
    adc   r14, r14, #0
    umlal r10, r14, \rb, r6     /* C*K */
    umlal r10, r14, r8, r7      /* D*J */
    .if (\preload == 1)
    ldrd  r8, \ra, [r0, #\off+8]  /* Next pair: D' in r8, C' in ra */
    .endif
    .if (\preload == 2)
    ldr   r8, [r0, #\off+8]      /* Odd path: A, most significant multiplier limb */
    .endif
    bic   r12, r10, #0x80000000
    str   r12, [r3, #4+\off]    /* Store limb */
    lsl   r12, r14, #1
    lsr   r14, r14, #31
    orr   r10, r12, r10, lsr #31
    .if (\preload == 1)
    ldr   r12, [r3, #\off+12]   /* Next pair: product limb 1 */
    .endif
    .endm

    /* re: register holding the most significant multiplier limb (A). */
    .macro END_MULT_OTHER_LINES_EVEN_LIMBS_P, off, re
    umlal r10, r14, \re, r7     /* A*J */
    bic   r12, r10, #0x80000000
    lsl   r11, r14, #1
    str   r12, [r3, #\off]
    orr   r10, r11, r10, lsr #31
    str   r10, [r3, #4+\off]
    .endm

    .macro MULT_EVEN_LIMBS, nbrLimbs
      START_MULT_EVEN_LIMBS
      .set offset, 8
      .rept (\nbrLimbs-2)/2
        MULT_FIRST_TWO_LINES offset
        .set offset, offset + 8
      .endr
      END_MULT_FIRST_TWO_LINES offset
      /* At this moment, the first two lines are complete */
      add   r3, r4, #8            /* Product pointer for the first pair of lines */
      sub   r2, r2, #2            /* (nbrLimbs-2)/2 iterations, counting by 2 */
1:
      START_MULT_OTHER_LINES_P
      .set mo_off, 8
      .set mo_pair, 1
      .rept (\nbrLimbs-2)/2 - 1
        .if (mo_pair & 1)
          MULT_OTHER_LINES_P mo_off, r9, r5, 1
        .else
          MULT_OTHER_LINES_P mo_off, r5, r9, 1
        .endif
        .set mo_off, mo_off + 8
        .set mo_pair, mo_pair + 1
      .endr
      /* Last pair: nothing to preload. */
      .if (mo_pair & 1)
        MULT_OTHER_LINES_P mo_off, r9, r5, 0
        .set mo_off, mo_off + 8
        END_MULT_OTHER_LINES_EVEN_LIMBS_P mo_off, r5
      .else
        MULT_OTHER_LINES_P mo_off, r5, r9, 0
        .set mo_off, mo_off + 8
        END_MULT_OTHER_LINES_EVEN_LIMBS_P mo_off, r9
      .endif
      add   r3, r3, #8
      subs  r2, r2, #2
      bne   1b
      mov   r2, #\nbrLimbs        /* Restore for copy_temp_product_to_product */
    .endm
  /*
                                 A  B | C  D | E  F  G
                                 H  I | J  K | L  M  N
                                =======+======+=======
                                AN BN |CN DN |EN FN GN
                            AM |BM CM |DM EM |FM GM
                         AL BL |CL DL |EL FL |GL
                     ---+------+------+------
                     AK |BK CK |DK EK |FK GK
                  AJ BJ |CJ DJ |EJ FJ |GJ
                  ------+------+------
              AI |BI CI |DI EI |FI GI
           AH BH |CH DH |EH FH |GH

  Before the outer loop, the first three lines are computed in groups of two limbs.
  The outer loop processes two lines at a time, in groups of two limbs.

 */

    .macro START_MULT_ODD_LIMBS
    ldrd r5, r6, [r1], #8       /* Get multiplicand limb r5=N, r6=M */
    ldr r7, [r1], #4            /* Get multiplicand limb r7=L */
    ldrd r3, r8, [r0]           /* Get multiplier limb #0 r3=G, r8=F */
    ldr r9, [r0, #8]            /* Get multiplier limb #2 r9=E */
    umull r10, r14, r3, r5      /* Compute product G*N */
    bic r11, r10, #0x80000000
    str r11, [r4]               /* Store product limb #0 */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r8, r5      /* Add product of limbs of both factors (F*N) */
    umlal r10, r14, r3, r6      /* Add product of limbs of both factors (G*M) */
    bic r11, r10, #0x80000000
    str r11, [r4, #4]           /* Store limb #1 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r9, r5      /* Add product of limbs of both factors (E*N) */
    umlal r10, r14, r8, r6      /* Add product of limbs of both factors (F*M) */
    umlal r10, r14, r3, r7      /* Add product of limbs of both factors (G*L) */
    bic r11, r10, #0x80000000
    str r11, [r4, #8]           /* Store limb #2 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    .endm

    .macro MULT_FIRST_THREE_LINES, offset
    mov r12, r9                 /* Get most significant limb of previous pair of multiplier (E) */
    umlal r10, r14, r8, r7      /* Add product of limbs of F*L */
    ldrd r8, r9, [r0, #\offset] /* Get limb of multiplier (r8=D, R9=C) */
    umlal r10, r14, r8, r5      /* Add product of limbs of D*N */
    umlal r10, r14, r12, r6     /* Add product of limbs of E*M */
    bic r11, r10, #0x80000000
    str r11, [r4, #\offset]     /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r9, r5      /* Add product of limbs of C*N */
    umlal r10, r14, r8, r6      /* Add product of limbs of D*M */
    umlal r10, r14, r12, r7     /* Add product of limbs of E*L */
    bic r12, r10, #0x80000000
    str r12, [r4, #4+\offset]   /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    .endm

    .macro END_MULT_FIRST_THREE_LINES, offset
    umlal r10, r14, r9, r6      /* Add product of limbs of A*M */
    umlal r10, r14, r8, r7      /* Add product of limbs of B*L */
    bic r11, r10, #0x80000000
    str r11, [r4, #\offset]     /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r9, r7      /* Add product of limbs of A*L */
    bic r11, r10, #0x80000000
    str r11, [r4, #4+\offset]
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    str r10, [r4, #8+\offset]
    .endm

    .macro START_MULT_OTHER_LINES_ODD_LIMBS
    ldrd r6, r7, [r1], #8       /* Get limb of multiplicand (r6=K, r7=J) and incr ptr */
    ldrd r8, r9, [r0]           /* Get multiplier limb #0 (r8=G, r9=F) */
    add r3, r4, r5, lsl #2      /* Point to limb #2 of product */
    mov r14, #0
    ldrd r10, r12, [r3]         /* Get limbs from product */
    umlal r10, r14, r8, r6      /* Add product of G*K */
    bic r11, r10, #0x80000000
    str r11, [r3], #4           /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    adds r10, r10, r12          /* Add most significant limb of product to carry */
    adc r14, r14, #0
    umlal r10, r14, r9, r6      /* Add product of limbs of F*K */
    umlal r10, r14, r8, r7      /* Add product of limbs of G*J */
    bic r12, r10, #0x80000000
    str r12, [r3], #4           /* Store limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    .endm

    .macro END_MULT_OTHER_LINES_ODD_LIMBS, offset_multiplier, offset_product
    ldr r12, [r0, #\offset_multiplier]/* Get most significant limb of multiplier (A) */
    umlal r10, r14, r12, r6     /* Add product of limbs of A*K */
    umlal r10, r14, r9, r7      /* Add product of limbs of B*J */
    ldr r11, [r3, #\offset_product] /* Add product limb */
    adds r10, r10, r11
    adc r14, r14, #0
    bic r11, r10, #0x80000000
    str r11, [r3, #\offset_product] /* Save limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r12, r7     /* Add product of limbs of A*J */
    bic r11, r10, #0x80000000
    str r11, [r3, #4+\offset_product] /* Save limb of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    str r10, [r3, #8+\offset_product] /* Save limb of product */
    .endm

    /* Odd path, last column group of a pair of lines.
       r8 = A (most significant multiplier limb), rb = B (the limb below it),
       r11 = product limb at offset off (both preloaded by preload=2). */
    .macro END_MULT_OTHER_LINES_ODD_LIMBS_P, off, rb
    umlal r10, r14, r8, r6      /* A*K */
    umlal r10, r14, \rb, r7     /* B*J */
    adds  r10, r10, r11         /* + product limb */
    adc   r14, r14, #0
    bic   r12, r10, #0x80000000
    lsl   r11, r14, #1
    lsr   r14, r14, #31
    str   r12, [r3, #\off]
    orr   r10, r11, r10, lsr #31
    umlal r10, r14, r8, r7      /* A*J */
    bic   r12, r10, #0x80000000
    lsl   r11, r14, #1
    str   r12, [r3, #4+\off]
    orr   r10, r11, r10, lsr #31
    str   r10, [r3, #8+\off]
    .endm

    /* Replaces the old MULT_ODD_LIMBS (nbrLimbs odd, 5..15).
       START_MULT_ODD_LIMBS, MULT_FIRST_THREE_LINES and
       END_MULT_FIRST_THREE_LINES are unchanged (they run once per call).
       The old START_MULT_OTHER_LINES, MULT_OTHER_LINES,
       END_MULT_OTHER_LINES_EVEN_LIMBS, START_MULT_OTHER_LINES_ODD_LIMBS and
       END_MULT_OTHER_LINES_ODD_LIMBS are no longer used and can be deleted. */
    .macro MULT_ODD_LIMBS, nbrLimbs
      START_MULT_ODD_LIMBS
      .set offset, 12
      .rept (\nbrLimbs-3)/2
        MULT_FIRST_THREE_LINES offset
        .set offset, offset + 8
      .endr
      END_MULT_FIRST_THREE_LINES offset
      /* At this moment, the first three lines are complete */
      add   r3, r4, #12           /* Product pointer (limb 3) */
      sub   r2, r2, #3            /* (nbrLimbs-3)/2 iterations, counting by 2 */
1:
      START_MULT_OTHER_LINES_P 0
      .set mo_off, 8
      .set mo_pair, 1
      .rept (\nbrLimbs-3)/2 - 1
        .if (mo_pair & 1)
          MULT_OTHER_LINES_P mo_off, r9, r5, 1
        .else
          MULT_OTHER_LINES_P mo_off, r5, r9, 1
        .endif
        .set mo_off, mo_off + 8
        .set mo_pair, mo_pair + 1
      .endr
      /* Last pair: preload A and the product limb for the END macro. */
      .if (mo_pair & 1)
        MULT_OTHER_LINES_P mo_off, r9, r5, 2
        .set mo_off, mo_off + 8
        END_MULT_OTHER_LINES_ODD_LIMBS_P mo_off, r5
      .else
        MULT_OTHER_LINES_P mo_off, r5, r9, 2
        .set mo_off, mo_off + 8
        END_MULT_OTHER_LINES_ODD_LIMBS_P mo_off, r9
      .endif
      add   r3, r3, #8
      subs  r2, r2, #2
      bne   1b
      mov   r2, #\nbrLimbs        /* Restore for copy_temp_product_to_product */
    .endm

ClassicalMult:
    push {r4-r11, lr}
    /* Get external values and pointers to buffers. */
    ldr r7, locGOT
.LPIC0:
    add r7, pc, r7
    ldr r3, arr_offset
    ldr r3, [r3, r7]                 /* r3 = Address of arr */
    ldr r4, arrAux_offset
    ldr r4, [r4, r7]                 /* r4 = Address of arrAux */
    add r0, r3, r0, lsl #2           /* r0 = Pointer to multiplier. */
    add r1, r0, r2, lsl #2           /* r1 = Pointer to multiplicand. */
    tbh [pc, r2, lsl #1]
.Lsize_table:
    .hword 0                         /* Entry not used */
    .hword (ClassicalMult1Limb  - .Lsize_table)/2
    .hword (ClassicalMult2Limbs - .Lsize_table)/2
    .hword (ClassicalMult3Limbs - .Lsize_table)/2
    .hword (Mult4Limbs  - .Lsize_table)/2
    .hword (Mult5Limbs  - .Lsize_table)/2
    .hword (Mult6Limbs  - .Lsize_table)/2
    .hword (Mult7Limbs  - .Lsize_table)/2
    .hword (Mult8Limbs  - .Lsize_table)/2
    .hword (Mult9Limbs  - .Lsize_table)/2
    .hword (Mult10Limbs - .Lsize_table)/2
    .hword (Mult11Limbs - .Lsize_table)/2
    .hword (Mult12Limbs - .Lsize_table)/2
    .hword (Mult13Limbs - .Lsize_table)/2
    .hword (Mult14Limbs - .Lsize_table)/2
    .hword (Mult15Limbs - .Lsize_table)/2
    .hword (Mult16Limbs - .Lsize_table)/2

ClassicalMult1Limb:
    ldrd r5, r6, [r0]            /* r5 = Multiplicand, r6 = Multiplier */
    umull r10, r14, r5, r6       /* Compute product */
    bic r9, r10, #0x80000000
    lsl r11, r14, #1             /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    strd r9, r10, [r0]           /* Save product */
    pop {r4-r11, pc}
locGOT:
    .word _GLOBAL_OFFSET_TABLE_-(.LPIC0+4)
arr_offset:
    .word arr(GOT)
arrAux_offset:
    .word arrAux(GOT)

ClassicalMult2Limbs:
    ldrd r5, r6, [r0]            /* r6: r5 = Multiplicand */
    ldrd r7, r8, [r0, #8]        /* r8: r7 = Multiplier */
    umull r10, r14, r5, r7
    bic r9, r10, #0x80000000
    str r9, [r0]                 /* Save limb #0 of product */
    lsl r11, r14, #1             /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r5, r8
    umlal r10, r14, r6, r7
    bic r9, r10, #0x80000000
    str r9, [r0, #4]             /* Save limb #1 of product */
    lsl r11, r14, #1             /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r6, r8
    bic r9, r10, #0x80000000
    str r9, [r0, #8]             /* Save limb #2 of product */
    lsl r11, r14, #1             /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    str r10, [r0, #12]           /* Save limb #3 of product */
    pop {r4-r11, pc}

ClassicalMult3Limbs:
    ldrd r5, r6, [r0]
    ldrd r7, r8, [r0, #8]       /* r7: r6: r5 = Multiplicand */
    ldrd r9, r12, [r0, #16]     /* r12: r9: r8 = Multiplier */
    umull r10, r14, r5, r8
    bic r11, r10, #0x80000000
    str r11, [r0]               /* Save limb #0 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r5, r9
    umlal r10, r14, r6, r8
    bic r11, r10, #0x80000000
    str r11, [r0, #4]           /* Save limb #1 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r12, r5
    umlal r10, r14, r6, r9
    umlal r10, r14, r7, r8
    bic r11, r10, #0x80000000
    str r11, [r0, #8]           /* Save limb #2 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r6, r12
    umlal r10, r14, r7, r9
    bic r11, r10, #0x80000000
    str r11, [r0, #12]          /* Save limb #3 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    lsr r14, r14, #31
    orr r10, r11, r10, lsr #31
    umlal r10, r14, r7, r12
    bic r9, r10, #0x80000000
    str r9, [r0, #16]           /* Save limb #4 of product */
    lsl r11, r14, #1            /* Compute carry: R14: R10 LSR 31*/
    orr r10, r11, r10, lsr #31
    str r10, [r0, #20]          /* Save limb #5 of product */
    pop {r4-r11, pc}

Mult4Limbs:
    MULT_EVEN_LIMBS 4
    b copy_temp_product_to_product
Mult5Limbs:
    MULT_ODD_LIMBS 5
    b copy_temp_product_to_product
Mult6Limbs:
    MULT_EVEN_LIMBS 6
    b copy_temp_product_to_product
Mult7Limbs:
    MULT_ODD_LIMBS 7
    b copy_temp_product_to_product
Mult8Limbs:
    MULT_EVEN_LIMBS 8
    b copy_temp_product_to_product
Mult9Limbs:
    MULT_ODD_LIMBS 9
    b copy_temp_product_to_product
Mult10Limbs:
    MULT_EVEN_LIMBS 10
    b copy_temp_product_to_product
Mult11Limbs:
    MULT_ODD_LIMBS 11
    b copy_temp_product_to_product
Mult12Limbs:
    MULT_EVEN_LIMBS 12
    b copy_temp_product_to_product
Mult13Limbs:
    MULT_ODD_LIMBS 13
    b copy_temp_product_to_product
Mult14Limbs:
    MULT_EVEN_LIMBS 14
    b copy_temp_product_to_product
Mult15Limbs:
    MULT_ODD_LIMBS 15
    b copy_temp_product_to_product
Mult16Limbs:
    MULT_EVEN_LIMBS 16
copy_temp_product_to_product:
copy_product_loop:
    ldrd  r8, r9, [r4], #8      /* Two limbs of temporary product */
    strd  r8, r9, [r0], #8      /* Two limbs of product */
    subs  r2, r2, #1
    bne   copy_product_loop
    pop   {r4-r11, pc}
    
    .global AbsSubtractAsm
    .thumb_func
    .type AbsSubtractAsm, %function
AbsSubtractAsm:
    push  {r4-r7}
    add   r12, r3, #1
    bic   r12, r12, #1
    add   r12, r2, r12, lsl #2     /* End of result: nbrLen rounded up to even */
    mov   r6, r3                   /* i = nbrLen */
    mov   r3, #0                   /* sign = 0 */
.Labs_cmp:
    subs  r6, r6, #1
    bmi   .Labs_sub                /* All limbs equal: difference is zero */
    ldr   r4, [r0, r6, lsl #2]
    ldr   r5, [r1, r6, lsl #2]
    cmp   r4, r5
    beq   .Labs_cmp
    bhs   .Labs_sub                /* minuend > subtrahend: no swap */
    mov   r3, #1                   /* sign = 1: exchange the operands */
    mov   r4, r0
    mov   r0, r1
    mov   r1, r4
.Labs_sub:
    cmp   r0, r0                   /* C = 1: no borrow */
.Labs_loop:
    ldrd  r4, r5, [r0], #8
    ldrd  r6, r7, [r1], #8
    sbcs  r4, r4, r6
    sbcs  r5, r5, r7
    bic   r4, r4, #0x80000000
    bic   r5, r5, #0x80000000
    strd  r4, r5, [r2], #8
    teq   r2, r12                  /* does not modify C */
    bne   .Labs_loop
    mov   r0, r3
    pop   {r4-r7}
    bx    lr

/* ------------------------------------------------------------------ */
/* Register map (h = nbrLen/2, B = base):
   Loop 1: r0 = &B[j], r4 = &B[h+j], r5 = &B[2h+j], r6 = &B[3h+j],
           r7, r8, r9 = raw sums (carry in bit 31), lr = &B[2h] (end).
   After loop 1: r0 = &B[h], r4 = &B[2h], r5 = &B[3h], r6 = &B[4h].        */
    .global ComputeFinalProductAsm
    .thumb_func
    .type ComputeFinalProductAsm, %function
ComputeFinalProductAsm:
    push  {r2, r3, r4-r11, lr}     /* sign at [sp], diff pointer at [sp,#4] */
    add   r4, r0, r1, lsl #1
    add   r5, r0, r1, lsl #2
    add   r6, r5, r1, lsl #1
    mov   lr, r5
    mov   r7, #0
    mov   r8, #0
    mov   r9, #0
.Lfp_loop1:
    ldr   r1, [r4]                 /* x = B[h+j]  */
    ldr   r2, [r5]                 /* y = B[2h+j] */
    ldr   r3, [r0], #4             /* z = B[j]    */
    ldr   r10, [r6], #4            /* w = B[3h+j] */
    add   r11, r1, r2
    add   r7, r11, r7, lsr #31     /* a1 = x + y + carry1First */
    bic   r11, r7, #0x80000000     /* t = a1 & MAX */
    add   r12, r3, r11
    add   r8, r12, r8, lsr #31     /* a2 = z + t + carry2Second */
    add   r12, r10, r11
    add   r9, r12, r9, lsr #31     /* a1' = w + t + carry1Second */
    bic   r1, r8, #0x80000000
    str   r1, [r4], #4             /* B[h+j]  = a2 & MAX */
    bic   r2, r9, #0x80000000
    str   r2, [r5], #4             /* B[2h+j] = a1' & MAX */
    cmp   r4, lr
    bne   .Lfp_loop1

    /* Process carries. */
    mov   r10, r5                  /* &B[3h]: end of the add/subtract loop */
    lsr   r1, r7, #31              /* carry1First */
    lsr   r2, r9, #31              /* carry1Second */
    ldr   r3, [r5]
    add   r2, r2, r1
    add   r2, r2, r3
    bic   r3, r2, #0x80000000
    str   r3, [r5]
.Lfp_c1:
    lsrs  r2, r2, #31
    beq   .Lfp_c1done
    add   r5, r5, #4
    cmp   r5, r6
    bhs   .Lfp_c1done
    ldr   r3, [r5]
    add   r2, r2, r3
    bic   r3, r2, #0x80000000
    str   r3, [r5]
    b     .Lfp_c1
.Lfp_c1done:
    lsr   r2, r8, #31              /* carry2Second */
    ldr   r3, [r4]
    add   r2, r2, r1
    add   r2, r2, r3
    bic   r3, r2, #0x80000000
    str   r3, [r4]
.Lfp_c2:
    lsrs  r2, r2, #31
    beq   .Lfp_c2done
    add   r4, r4, #4
    cmp   r4, r6
    bhs   .Lfp_c2done
    ldr   r3, [r4]
    add   r2, r2, r3
    bic   r3, r2, #0x80000000
    str   r3, [r4]
    b     .Lfp_c2
.Lfp_c2done:

    /* Compute final product: B[h..] +/-= diff. r0 = &B[h], r10 = &B[3h]. */
    ldr   r2, [sp]
    ldr   r3, [sp, #4]
    cmp   r2, #0
    bne   .Lfp_sub
    mov   r9, #0                   /* raw carry */
.Lfp_add:
    ldrd  r4, r5, [r0]
    ldrd  r7, r8, [r3], #8
    add   r4, r4, r7
    add   r4, r4, r9, lsr #31
    add   r5, r5, r8
    add   r9, r5, r4, lsr #31
    bic   r7, r4, #0x80000000
    bic   r8, r9, #0x80000000
    strd  r7, r8, [r0], #8
    cmp   r0, r10
    bne   .Lfp_add
    lsrs  r1, r9, #31
    beq   .Lfp_done
.Lfp_addprop:
    cmp   r0, r6
    bhs   .Lfp_done
    ldr   r4, [r0]
    add   r4, r4, r1
    bic   r5, r4, #0x80000000
    str   r5, [r0], #4
    lsrs  r1, r4, #31
    bne   .Lfp_addprop
    b     .Lfp_done
.Lfp_sub:
    cmp   r0, r0                   /* C = 1: no borrow */
.Lfp_subloop:
    ldrd  r4, r5, [r0]
    ldrd  r7, r8, [r3], #8
    sbcs  r4, r4, r7
    sbcs  r5, r5, r8
    bic   r4, r4, #0x80000000
    bic   r5, r5, #0x80000000
    strd  r4, r5, [r0], #8
    teq   r0, r10                  /* does not modify C */
    bne   .Lfp_subloop
    bcs   .Lfp_done                /* C = 1: no borrow left */
.Lfp_subprop:
    cmp   r0, r6
    bhs   .Lfp_done
    ldr   r4, [r0]
    subs  r4, r4, #1               /* C = 0 if the limb was 0: borrow goes on */
    bic   r4, r4, #0x80000000
    str   r4, [r0], #4
    bcc   .Lfp_subprop
.Lfp_done:
    pop   {r2, r3, r4-r11, pc}
    
    .end
