import svgwrite
import sys
import os
import csv
from operator import itemgetter

def rev_comp(st):
    nn = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', '.': '.'}
    return "".join(nn[n] for n in reversed(st))

def parseSitesFile(infile, category):
    hits = []
    header = []
    cols_to_keep = ['Chr.Start.End','Cutsite','Discoscore','BpsBetween','Cutsite_Ends','PAIR_IDs','cluster','macs_score','macs_pos',
                    'left_ID','left_Seq','left_Alignment','left_Pos','left_MM','left_Score','left_qc',
                    'right_ID','right_Seq','right_Alignment','right_Pos','right_MM','right_Score','right_qc']
    if category == "L":
        possible_categories = ['a1_a1rc']
    elif category == "R":
        possible_categories = ['a2rc_a2']
    elif category == "LR":
        possible_categories = ['a1_a2', 'a2rc_a1rc']

    with open(infile, 'r') as f:
        for line in f:
            line_items = line.split('\t')
            # Store header line
            if "Discoscore" in line:
                header = line_items
                continue
            #Store hit
            hit_dict = {}
            for i, x in enumerate(line_items):
                x = x.strip()
                if x.isdigit():
                    x = int(x)
                if header[i] in cols_to_keep:
                    hit_dict[header[i]] = x
            if hit_dict['PAIR_IDs'] in possible_categories:
                #if hit_dict['PAIR_IDs'] == 'a1_a2':
                    #nothing to change
                #print(hit_dict['PAIR_IDs']+' in possible categories')
                if hit_dict['PAIR_IDs'] == 'a2rc_a1rc':
                    new_left_alignment = rev_comp(hit_dict['right_Alignment'])
                    new_right_alignment = rev_comp(hit_dict['left_Alignment'])
                    new_left_ID = hit_dict['right_ID']
                    new_right_ID = hit_dict['left_ID']
                    new_left_pos = hit_dict['right_Pos']
                    new_right_pos = hit_dict['left_Pos']
                    new_left_mm = hit_dict['right_MM']
                    new_right_mm = hit_dict['left_MM']

                    hit_dict['left_Alignment'] = new_left_alignment
                    hit_dict['right_Alignment'] = new_right_alignment

                    hit_dict['left_ID'] = new_left_ID
                    hit_dict['right_ID'] = new_right_ID

                    hit_dict['left_Pos'] = new_left_pos
                    hit_dict['right_Pos'] = new_right_pos

                    hit_dict['left_MM'] = new_left_mm
                    hit_dict['right_MM'] = new_right_mm
                hits.append(hit_dict)
    return hits

def visualizeOfftargets(infile, outfile, arm1, arm2, category, method, title=None):

    box_size = 16
    colors = {'G': '#F5F500', 'A': '#FF5454', 'T': '#00D118', 'C': '#26A8FF', 'N': '#B3B3B3'} #, '.': '#000000'}

    output_folder = os.path.dirname(outfile)

    if not os.path.exists(output_folder) and output_folder != '':
        os.makedirs(output_folder)

    # Get offtargets array from file
    offtargets  = parseSitesFile(infile, category)

    # Adjust arm info for homodimer runs
    if category == "L":
        arm2 = rev_comp(arm1)
    if category == "R":
        arm1 = rev_comp(arm2)

    if method == "substitution":
        armMethodTxt = "Score"
    else:
        armMethodTxt = "MM"

    # Initiate canvas
    dwg = svgwrite.Drawing(outfile + '.svg', size=('100%', '100%'))

    # Define top and left margins
    x_offset = 20
    y_offset = 50

    # Header line for figure
    if title is None:
        dwg.add(dwg.text("Distal-Seq Off Targets: "+category, insert=(x_offset, 30), style="font-size:20px; font-family:Arial"))
    else:
        # Define top and left margins
        dwg.add(dwg.text("Distal-Seq Off Targets: "+title+" "+category, insert=(x_offset, 30), style="font-size:20px; font-family:Arial"))

    # Draw Arm1 ID (1st column)
    x = x_offset
    y = y_offset + box_size - 2
    dwg.add(dwg.text("Pos", insert=(x, y), style="font-size:15px; font-family:Arial"))
    # Draw arm1 sequence (2nd column)
    # ARM1
    for i, c in enumerate(arm1):
        y = y_offset
        x = 28 + x_offset + i * box_size
        dwg.add(dwg.rect((x, y), (box_size, box_size), fill=colors[c]))
        dwg.add(dwg.text(c, insert=(x + 3, y + box_size - 3), fill='black', style="font-size:15px; font-family:Courier"))

    # Draw Spacer distance (3st column)
    x = x_offset + box_size * (len(arm1) + 2.5)
    y = y_offset + box_size + 5
    dwg.add(dwg.text("Spacer",insert=(x, y - 15), style="font-size:15px; font-family:Arial"))
    dwg.add(dwg.text("[bp]", insert=(x, y), style="font-size:15px; font-family:Arial"))

    # Draw Arm2 sequence (4th column)
    # ARM2
    for i, c in enumerate(arm2):
        y = y_offset
        x = 28 + x_offset + (box_size * (len(arm2) + .5)) + 60 + (i * box_size)
        dwg.add(dwg.rect((x, y), (box_size, box_size), fill=colors[c]))
        dwg.add(dwg.text(c, insert=(x + 3, y + box_size - 3), fill='black', style="font-size:15px; font-family:Courier"))

    # Draw Arm2 ID (5th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 6.8)
    y = y_offset + box_size - 2
    dwg.add(dwg.text("Pos", insert=(x, y), style="font-size:15px; font-family:Arial"))

    # Draw Disco score (6th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 9)
    y = y_offset + box_size + 5
    dwg.add(dwg.text("DISCO", insert=(x, y - 15), style="font-size:15px; font-family:Arial"))
    dwg.add(dwg.text("Score", insert=(x, y), style="font-size:15px; font-family:Arial"))

    # Draw MACS score (7th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 12.5)
    y = y_offset + box_size + 5
    dwg.add(dwg.text("MACS", insert=(x, y - 15), style="font-size:15px; font-family:Arial"))
    dwg.add(dwg.text("Score", insert=(x, y), style="font-size:15px; font-family:Arial"))

    #Draw arm1 mismatches (8th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 16)
    dwg.add(dwg.text("Arm1", insert=(x, y - 15), style="font-size:15px; font-family:Arial"))
    dwg.add(dwg.text(armMethodTxt, insert=(x, y), style="font-size:15px; font-family:Arial"))

    #Draw arm2 mismatches (9th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 19)
    dwg.add(dwg.text("Arm2", insert=(x, y - 15), style="font-size:15px; font-family:Arial"))
    dwg.add(dwg.text(armMethodTxt, insert=(x, y), style="font-size:15px; font-family:Arial"))

    #Draw cutsite coordinates (10th column)
    x = x_offset + box_size * (len(arm1) + len(arm2) + 22)
    y = y_offset + box_size - 2
    dwg.add(dwg.text("Coordinates", insert=(x, y), style="font-size:15px; font-family:Arial"))

    # Draw aligned sequence rows
    y_offset += 10  # leave gap after target sequence
    for j, seq in enumerate(offtargets):
        # process arms and fix seq/alignment orientation
        seq['arm1_idx'] = seq['left_ID']
        seq['arm1_alignment'] = seq['left_Alignment']
        if method == "substitution":
            seq['arm1_mm'] = seq['left_Score']
        else:
            seq['arm1_mm'] = seq['left_MM']
        seq['arm1_pos'] = seq['left_Pos']
        seq['arm2_idx'] = seq['right_ID']
        seq['arm2_alignment'] = seq['right_Alignment']
        if method == "substitution":
            seq['arm2_mm'] = seq['right_Score']
        else:
            seq['arm2_mm'] = seq['right_MM']
        seq['arm2_pos'] = seq['right_Pos']

        #Calculate window size
        hit_chr, hit_coords = seq["Chr.Start.End"].split(":")
        win_start, win_end = hit_coords.split("-")
        window_size = (int(win_end) - int(win_start)) / 2

        # Draw Arm1 ID (1st column)
        arm1_relative_pos = int(seq['arm1_pos'] - window_size)
        if str(arm1_relative_pos)[0] == '-':
            x = x_offset - 5
        else:
            x = x_offset
        y = y_offset + box_size * (j + 2) - 2
        dwg.add(dwg.text(arm1_relative_pos, insert=(x, y), style="font-size:15px; font-family:Arial"))

        # get arm1 left and arm2 right
        #ARM1
        y = y_offset + j * box_size
        for i, c in enumerate(seq['arm1_alignment']):
            x = 28 + x_offset + i * box_size
            if c == ".":
                dwg.add(dwg.text(u"\u2022", insert=(x + 3, 2 * box_size + y - 3), fill='black', style="font-size:10px; font-family:Courier"))
            else:
                dwg.add(dwg.rect((x, box_size + y), (box_size, box_size), fill=colors[c]))
                dwg.add(dwg.text(c, insert=(x + 3, 2 * box_size + y - 3), fill='black', style="font-size:15px; font-family:Courier"))

        #META
        x = x_offset + box_size * (len(arm1) + 2.5)
        y = y_offset + box_size * (j + 2) - 2
        sa = "font-size:14px; font-family:Arial"
        sc = "font-size:14px; font-family:courier"
        # If this is the target sequence, output it in red
        distance_text = dwg.text(str(seq['BpsBetween']), insert=(x, y), fill='black', style=sa)
        dwg.add(distance_text)

        #ARM2
        y = y_offset + j * box_size
        for i, c in enumerate(seq['arm2_alignment']):
            x = 28 + x_offset + (box_size * (len(arm2) + .5)) + 60 + (i * box_size)
            if c == ".":
                dwg.add(dwg.text(u"\u2022", insert=(x + 3, 2 * box_size + y - 3), fill='black', style="font-size:10px; font-family:Courier"))
            else:
                dwg.add(dwg.rect((x, box_size + y), (box_size, box_size), fill=colors[c]))
                dwg.add(dwg.text(c, insert=(x + 3, 2 * box_size + y - 3), fill='black', style="font-size:15px; font-family:Courier"))

        y = y_offset + box_size * (j + 2) - 2

        # Draw Arm2 ID (5th column)
        arm2_relative_pos = int(seq['arm2_pos']-window_size)
        if str(arm2_relative_pos)[0] == '-':
            x = x_offset + box_size * (len(arm1) + len(arm2) + 6.8) - 5
        else:
            x = x_offset + box_size * (len(arm1) + len(arm2) + 6.8)
        dwg.add(dwg.text(arm2_relative_pos, insert=(x, y), style="font-size:15px; font-family:Arial"))

        # Draw Disco score (6th column)
        x = x_offset + box_size * (len(arm1) + len(arm2) + 9)
        disco_score_text = dwg.text(str(seq['Discoscore']), insert=(x , y), fill='black', style=sa)
        dwg.add(disco_score_text)

        # Draw MACS score (7th column)
        x = x_offset + box_size * (len(arm1) + len(arm2) + 12.5)
        disco_score_text = dwg.text(str(seq['macs_score']), insert=(x , y), fill='black', style=sa)
        dwg.add(disco_score_text)

        # Draw Arm1 MM (8th column)
        x = x_offset + box_size * (len(arm1) + len(arm2) + 16)
        arm1_mm_text = dwg.text(str(seq['arm1_mm']), insert=(x , y), fill='black', style=sa)
        dwg.add(arm1_mm_text)

        # Draw Arm2 MM (9th column)
        x = x_offset + box_size * (len(arm1) + len(arm2) + 19)
        arm2_mm_text = dwg.text(str(seq['arm2_mm']), insert=(x , y), fill='black', style=sa)
        dwg.add(arm2_mm_text)

        # Draw Cutsite coords (10th column)
        x = x_offset + box_size * (len(arm1) + len(arm2) + 22)
        coords_text = dwg.text(str(f"{hit_chr}:{seq['Cutsite']}"), insert=(x, y), fill='black', style=sc)
        dwg.add(coords_text)

    dwg.save()

def main():
    if len(sys.argv) >= 6:
        if len(sys.argv) == 7:
            title = sys.argv[6]
        else:
            title = None
        visualizeOfftargets(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6], title=title)
    else:
        print ('Usage: python draw_hits.py INFILE OUTFILE ARM1 ARM2 CATEGORY METHOD [TITLE]')
        print ('Usage:       ARM1 and ARM2: TALEN arms, direction ARM1 5p-3p, ARM2 3p-5p')
        print ('Usage:       CATEGORY     : either L, R or LR')
        print ('Usage:       METHOD       : either mismatches or substitution')


if __name__ == '__main__':
    main()
