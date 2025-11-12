#!/usr/bin/env python3
"""
run_compare_and_alert.py

Wrapper that runs profile comparison and generates alerts.
Adapted from smittvarnings_app for MIMOSA outbreak detection.
"""

import argparse
import os
import subprocess
import sys
import datetime
import smtplib
import json
from email.message import EmailMessage
from pathlib import Path
from typing import List, Dict, Optional


def send_email(subject: str, body: str, to_addr: str) -> None:
    """Send email alert if SMTP is configured."""
    host = os.environ.get("SMTP_HOST")
    port = int(os.environ.get("SMTP_PORT", "587"))
    user = os.environ.get("SMTP_USER")
    pwd = os.environ.get("SMTP_PASS")
    
    if not host or not to_addr:
        print("SMTP not configured (SMTP_HOST or ALERT_TO missing); skipping email")
        return
    
    msg = EmailMessage()
    msg.set_content(body)
    msg["Subject"] = subject
    msg["From"] = user or "mimosa-outbreak@example.com"
    msg["To"] = to_addr
    
    try:
        with smtplib.SMTP(host, port, timeout=10) as s:
            s.starttls()
            if user and pwd:
                s.login(user, pwd)
            s.send_message(msg)
        print(f"✅ Email alert sent to {to_addr}")
    except Exception as e:
        print(f"❌ Failed to send email: {e}")


def notify_desktop(summary: str) -> None:
    """Send desktop notification if available."""
    try:
        subprocess.run(["notify-send", "MIMOSA Outbreak Alert", summary], 
                      check=False, timeout=5)
    except (FileNotFoundError, subprocess.TimeoutExpired):
        pass


def save_alert_json(matches: List[str], alert_file: str, metadata: Dict) -> None:
    """Save alert data in JSON format for MIMOSA integration."""
    alert_data = {
        "timestamp": datetime.datetime.utcnow().isoformat() + "Z",
        "alert_type": "outbreak_detection",
        "source": "fast_profiles",
        "threshold": metadata.get("threshold", 10),
        "organism": metadata.get("organism", "unknown"),
        "matches_count": len(matches),
        "matches": []
    }
    
    for match_line in matches:
        parts = match_line.strip().split('\t')
        if len(parts) >= 5:
            alert_data["matches"].append({
                "sample_a": parts[0],
                "sample_b": parts[1],
                "differences": int(parts[2]) if parts[2].isdigit() else -1,
                "compared_loci": int(parts[3]) if parts[3].isdigit() else -1,
                "percent_diff": float(parts[4]) if parts[4].replace('.', '').isdigit() else 0.0
            })
    
    with open(alert_file, 'w') as f:
        json.dump(alert_data, f, indent=2)
    
    print(f"✅ Alert data saved to {alert_file}")


def save_alert_markdown(matches: List[str], markdown_file: str, metadata: Dict, args) -> None:
    """Generate human-readable markdown summary for fast profiles alert."""
    try:
        organism = metadata.get("organism", "Unknown")
        threshold = metadata.get("threshold", 10)
        timestamp = datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M:%S UTC")
        
        markdown_content = f"""# ⚡ Fast Profiles Outbreak Alert

## Alert Summary
- **🕐 Timestamp:** {timestamp}
- **🦠 Organism:** `{organism}`
- **📏 Distance Threshold:** ≤{threshold} allelic differences
- **🎯 Matches Found:** {len(matches)} close genetic matches
- **🚨 Alert Level:** {'🔥 HIGH' if len(matches) >= 5 else '⚠️ MODERATE' if len(matches) >= 2 else '📊 LOW'}

## Why This Alert Was Generated

This fast profiles alert was triggered because **{len(matches)} samples** were found to have genetic similarity **within {threshold} allelic differences** of existing reference samples. This suggests potential:

- 🦠 **Outbreak cluster expansion**
- 🔗 **Epidemiological links between cases**  
- 🏥 **Healthcare-associated transmission**
- 🌍 **Geographic clustering of related strains**

## 📊 Detailed Match Analysis

"""
        
        if matches:
            markdown_content += "| New Sample | Reference Sample | Allelic Differences | Compared Loci | Similarity % |\n"
            markdown_content += "|------------|------------------|-------------------|---------------|-------------|\n"
            
            for i, match in enumerate(matches[:20], 1):  # Show top 20 matches
                parts = match.strip().split('\t')
                if len(parts) >= 5:
                    sample_a = parts[0]
                    sample_b = parts[1]
                    diffs = parts[2]
                    compared = parts[3]
                    pct_diff = parts[4]
                    
                    # Calculate similarity percentage
                    try:
                        similarity = 100 - float(pct_diff)
                        similarity_str = f"{similarity:.1f}%"
                    except:
                        similarity_str = "N/A"
                    
                    # Add urgency indicators
                    urgency = ""
                    try:
                        diff_count = int(diffs)
                        if diff_count <= 2:
                            urgency = " 🔥"
                        elif diff_count <= 5:
                            urgency = " ⚠️"
                    except:
                        pass
                    
                    markdown_content += f"| `{sample_a}`{urgency} | `{sample_b}` | {diffs} | {compared} | {similarity_str} |\n"
            
            if len(matches) > 20:
                markdown_content += f"| ... | ... | *({len(matches)-20} more matches)* | ... | ... |\n"
        
        markdown_content += f"""

### 🔍 Match Analysis Summary

"""
        
        # Analyze match distribution
        very_close = sum(1 for match in matches if match.split('\t')[2].isdigit() and int(match.split('\t')[2]) <= 2)
        close = sum(1 for match in matches if match.split('\t')[2].isdigit() and 3 <= int(match.split('\t')[2]) <= 5)
        moderate = len(matches) - very_close - close
        
        markdown_content += f"""
- **🔥 Very Close Matches (≤2 differences):** {very_close}
- **⚠️ Close Matches (3-5 differences):** {close}  
- **📊 Moderate Matches (6-{threshold} differences):** {moderate}

### 🎯 Risk Assessment

"""
        
        if very_close > 0:
            markdown_content += """
**🚨 HIGH RISK:** Very close genetic matches detected! This strongly suggests:
- Recent transmission events
- Common source outbreak
- Immediate epidemiological investigation recommended
"""
        elif close > 0:
            markdown_content += """
**⚠️ MODERATE RISK:** Close genetic matches found. Consider:
- Enhanced surveillance in affected areas
- Review of infection control measures
- Contact tracing if epidemiologically linked
"""
        else:
            markdown_content += """
**📊 LOW RISK:** Matches within expected background diversity. Monitor for:
- Temporal clustering
- Geographic patterns
- Additional similar samples
"""
        
        markdown_content += f"""

### 📋 Technical Details

- **New Profile File:** `{Path(args.new).name}`
- **Reference Database:** `{args.ref_dir}`
- **Analysis Method:** Numpy-optimized allelic comparison
- **Block Size:** {args.block_size} samples per batch

### 🔬 Next Steps

1. **🔍 Epidemiological Investigation**
   - Review temporal and geographic distribution of matched samples
   - Identify potential transmission links
   - Check for common healthcare exposures

2. **📊 Enhanced Surveillance**  
   - Monitor for additional similar samples
   - Alert relevant public health authorities
   - Consider whole genome sequencing for confirmation

3. **🛡️ Infection Control**
   - Review infection prevention measures
   - Consider isolation precautions if healthcare-associated
   - Implement targeted screening if indicated

4. **🌳 Phylogenetic Analysis**
   - Cross-reference with ReporTree results for confirmation
   - Generate detailed phylogenetic trees
   - Validate findings with independent analysis

---
*Generated by MIMOSA Fast Profiles Analysis*  
*Threshold: {threshold} allelic differences | Samples analyzed: {len(matches)} matches*  
*Analysis completed at {timestamp}*
"""
        
        with open(markdown_file, 'w') as f:
            f.write(markdown_content)
        
        print(f"✅ Markdown alert saved to {markdown_file}")
        
    except Exception as e:
        print(f"❌ Failed to generate markdown alert: {e}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Compare profiles and generate outbreak alerts")
    parser.add_argument("--ref-dir", required=True, help="Directory with reference numpy files")
    parser.add_argument("--new", required=True, help="TSV file with new profiles")
    parser.add_argument("--threshold", type=int, default=10, help="Distance threshold for alerts")
    parser.add_argument("--out-dir", default="outbreak_detection/fast_profiles/alerts", 
                       help="Output directory for alerts")
    parser.add_argument("--block-size", type=int, default=10000, help="Block size for comparison")
    parser.add_argument("--organism", help="Organism type for metadata")
    
    args = parser.parse_args()
    
    # Create output directory
    os.makedirs(args.out_dir, exist_ok=True)
    
    # Prepare comparison command
    script_dir = Path(__file__).parent
    compare_script = script_dir / "compare_new_to_ref.py"
    
    cmd = [
        sys.executable, str(compare_script),
        "--ref-dir", args.ref_dir,
        "--new", args.new,
        "--threshold", str(args.threshold),
        "--block-size", str(args.block_size)
    ]
    
    print(f"🔍 Running profile comparison: {' '.join(cmd)}")
    
    # Run comparison
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    except Exception as e:
        print(f"❌ Failed to run comparison: {e}")
        return 1
    
    if result.returncode != 0:
        print(f"❌ Comparison failed: {result.stderr}")
        return result.returncode
    
    # Process results
    output_lines = result.stdout.strip().splitlines()
    if not output_lines:
        print("ℹ️ No matches found")
        return 0
    
    # Skip header if present
    matches = []
    for line in output_lines:
        if line.startswith("sampleA"):
            continue  # Skip header
        if line.strip():
            matches.append(line)
    
    if not matches:
        print("ℹ️ No matches found after filtering")
        return 0
    
    # Generate alert files
    timestamp = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    organism_suffix = f"_{args.organism}" if args.organism else ""
    
    # TSV alert file
    tsv_alert_file = os.path.join(args.out_dir, f"matches{organism_suffix}_{timestamp}.tsv")
    with open(tsv_alert_file, 'w') as f:
        f.write("sampleA\tsampleB\tdiffs\tcompared_loci\tpct_diff\n")
        for match in matches:
            f.write(match.rstrip() + "\n")
    
    # JSON alert file for MIMOSA integration
    json_alert_file = os.path.join(args.out_dir, f"alert{organism_suffix}_{timestamp}.json")
    metadata = {
        "threshold": args.threshold,
        "organism": args.organism or "unknown",
        "new_profile_file": args.new,
        "ref_dir": args.ref_dir
    }
    save_alert_json(matches, json_alert_file, metadata)
    
    # Generate markdown alert
    markdown_alert_file = os.path.join(args.out_dir, f"alert{organism_suffix}_{timestamp}.md")
    save_alert_markdown(matches, markdown_alert_file, metadata, args)
    
    # Generate summary
    summary = f"🚨 OUTBREAK ALERT: Found {len(matches)} close matches (threshold={args.threshold})"
    if args.organism:
        summary += f" for {args.organism}"
    
    print(summary)
    print(f"📁 Alert files saved:")
    print(f"   - TSV: {tsv_alert_file}")
    print(f"   - JSON: {json_alert_file}")
    print(f"   - Markdown: {markdown_alert_file}")
    
    # Send notifications
    alert_to = os.environ.get("ALERT_TO")
    if alert_to:
        body_lines = [
            f"MIMOSA outbreak detection alert",
            f"",
            f"Organism: {args.organism or 'Unknown'}",
            f"Threshold: {args.threshold}",
            f"Matches found: {len(matches)}",
            f"New profiles: {args.new}",
            f"",
            f"Top matches:",
        ]
        body_lines.extend(matches[:10])  # Show first 10 matches
        
        body = "\n".join(body_lines)
        send_email("MIMOSA Outbreak Alert: Close matches detected", body, alert_to)
    
    # Desktop notification
    desktop_summary = f"Found {len(matches)} close matches"
    if args.organism:
        desktop_summary += f" ({args.organism})"
    notify_desktop(desktop_summary)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())